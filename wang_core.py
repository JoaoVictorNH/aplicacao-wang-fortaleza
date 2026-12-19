"""Núcleo da replicação de Wang et al. (2026), SCS 149:107809 — sem dependência do Earth Engine.

Funções puras: reclassificação da cobertura, estatísticas por bloco, métricas de paisagem
(PD, LSI, LPI), rasterização local de edificações, floresta causal DML e testes.
"""
from __future__ import annotations

import time

import numpy as np
import pandas as pd
from scipy import ndimage, stats

CLASSES = ["Tree", "Grass", "Crop", "Bare", "Water", "Bld", "Imp"]   # códigos 1..7 (0 = sem dado)
CODE = {c: i + 1 for i, c in enumerate(CLASSES)}
CONFIG_CLASSES = ["Tree", "Grass", "Crop", "Bare", "Water", "Bld"]   # 6 classes × 3 métricas = 18 (H12)


# ----------------------------------------------------------------- cobertura do solo --
def reclass_landcover(wc, bld_frac, mapping, bld_thr=0.5, bld_only_builtup=False):
    """WorldCover (códigos ESA) → 7 classes; pixel com ≥ bld_thr de pegada GBA vira Building (H06, H07)."""
    lut = np.zeros(256, np.uint8)
    for k, v in mapping.items():
        lut[int(k)] = CODE[v]
    wc_i = np.nan_to_num(wc, nan=0).astype(np.uint8)
    lc = lut[wc_i]
    b = np.nan_to_num(bld_frac, nan=0) >= bld_thr
    if bld_only_builtup:
        b &= wc_i == 50
    lc[b & (lc > 0)] = CODE["Bld"]
    return lc


def up(a, f, shape):
    """Replica um raster grosso alinhado (fator inteiro f) para a grade fina."""
    return np.repeat(np.repeat(a, f, axis=0), f, axis=1)[: shape[0], : shape[1]]


# ------------------------------------------------------------ estatísticas por bloco --
def block_sums(ids, n, values=None, mask=None, weights=None):
    """Soma (de values×weights) e soma de pesos por bloco 1..n, ignorando NaN."""
    ok = ids > 0
    if mask is not None:
        ok &= mask
    if values is not None:
        ok &= np.isfinite(values)
    w = np.ones(int(ok.sum())) if weights is None else np.asarray(weights)[ok].astype("float64")
    idx = ids[ok]
    sw = np.bincount(idx, weights=w, minlength=n + 1)
    s = np.bincount(idx, weights=w * values[ok], minlength=n + 1) if values is not None else None
    return s, sw


def block_mean(ids, n, values, mask=None, weights=None):
    s, sw = block_sums(ids, n, values, mask, weights)
    out = np.full(n + 1, np.nan)
    good = sw > 0
    out[good] = s[good] / sw[good]
    return out


def landcover_shares(ids, n, lc):
    """Percentual de cada classe por bloco (sobre pixels com dado); soma = 100% (Eq. 1)."""
    ok = ids > 0
    bc = np.bincount(ids[ok].astype(np.int64) * 8 + lc[ok], minlength=(n + 1) * 8).reshape(n + 1, 8)
    valid = bc[:, 1:].sum(1)
    with np.errstate(invalid="ignore", divide="ignore"):
        sh = bc[:, 1:] / valid[:, None] * 100
    df = pd.DataFrame(sh, columns=[f"P_{c}" for c in CLASSES])
    df["n_px_valid"], df["n_px_total"] = valid, bc.sum(1)
    return df


def landscape_metrics(ids, lc, n, classes=CONFIG_CLASSES):
    """PD (n/100 ha), LSI e LPI (%) por classe e bloco, vizinhança de 8 (H12).

    LSI = 0,25·E / √A (FRAGSTATS, nível de classe), E = arestas de célula entre a classe e
    qualquer outra coisa (inclui o limite do bloco), A = nº de células da classe.
    """
    s8 = np.ones((3, 3), bool)
    k = len(classes)
    out = np.full((n + 1, 3 * k), np.nan)
    for bid, sl in enumerate(ndimage.find_objects(ids, max_label=n), start=1):
        if sl is None:
            continue
        blk = ids[sl] == bid
        L = lc[sl]
        npx = int((blk & (L > 0)).sum())
        if npx == 0:
            continue
        ha = npx * 0.01
        for j, c in enumerate(classes):
            m = blk & (L == CODE[c])
            a = int(m.sum())
            if a == 0:
                out[bid, j], out[bid, 2 * k + j] = 0.0, 0.0
                continue
            lab, npatch = ndimage.label(m, structure=s8)
            sizes = np.bincount(lab.ravel())[1:]
            p = np.pad(m, 1)
            c0 = p[1:-1, 1:-1]
            e = int((c0 & ~p[:-2, 1:-1]).sum() + (c0 & ~p[2:, 1:-1]).sum()
                    + (c0 & ~p[1:-1, :-2]).sum() + (c0 & ~p[1:-1, 2:]).sum())
            out[bid, j] = npatch / ha * 100
            out[bid, k + j] = 0.25 * e / np.sqrt(a)
            out[bid, 2 * k + j] = sizes.max() / npx * 100
    cols = [f"PD_{c}" for c in classes] + [f"LSI_{c}" for c in classes] + [f"LPI_{c}" for c in classes]
    return pd.DataFrame(out, columns=cols)


def rasterize_buildings(gdf, height_col, X0, Y1, W, H, res=10.0, factor=4, stripe=256):
    """Pegadas vetoriais → fração de edificação, altura média e média de h² por pixel de `res` m.
    Rasteriza a res/factor m em faixas para caber na memória (caminho local, sem Earth Engine)."""
    from rasterio import features
    from rasterio.transform import from_origin

    frac = np.zeros((H, W), "float32")
    hm = np.full((H, W), np.nan, "float32")
    h2 = np.full((H, W), np.nan, "float32")
    sidx = gdf.sindex
    fine = res / factor
    hv_all = pd.to_numeric(gdf[height_col], errors="coerce").to_numpy("float64")
    for r0 in range(0, H, stripe):
        h = min(stripe, H - r0)
        top, bot = Y1 - r0 * res, Y1 - (r0 + h) * res
        sel = list(sidx.intersection((X0, bot, X0 + W * res, top)))
        if not sel:
            continue
        geoms = gdf.geometry.iloc[sel]
        hv = hv_all[sel]
        T = from_origin(X0, top, fine, fine)
        shape = (h * factor, W * factor)
        m = features.rasterize(((g, 1) for g in geoms), out_shape=shape, transform=T, fill=0, dtype="uint8")
        okh = np.isfinite(hv) & (hv > 0)
        hr = features.rasterize(((g, float(v)) for g, v in zip(geoms[okh], hv[okh])), out_shape=shape,
                                transform=T, fill=0, dtype="float32") if okh.any() else np.zeros(shape, "float32")
        mh = (m > 0) & (hr > 0)
        rs = lambda a: a.reshape(h, factor, W, factor).sum(axis=(1, 3))
        frac[r0:r0 + h] = rs(m.astype("float32")) / factor ** 2
        cnt = rs(mh.astype("float32"))
        with np.errstate(invalid="ignore", divide="ignore"):
            hm[r0:r0 + h] = np.where(cnt > 0, rs(np.where(mh, hr, 0)) / cnt, np.nan)
            h2[r0:r0 + h] = np.where(cnt > 0, rs(np.where(mh, hr.astype("float64") ** 2, 0)) / cnt, np.nan)
    return frac, hm, h2


# ------------------------------------------------------------------- autocorrelação --
def morans_i(xy, z, k=8, n_perm=199, seed=0):
    """I de Moran com vizinhança kNN (k=8) padronizada por linha e p-valor por permutação (H18)."""
    from sklearn.neighbors import NearestNeighbors

    z = np.asarray(z, float)
    z = z - z.mean()
    nb = NearestNeighbors(n_neighbors=k + 1).fit(xy).kneighbors(xy, return_distance=False)[:, 1:]
    denom = (z ** 2).sum()
    I = float((z[:, None] * z[nb]).sum() / k / denom)
    rng = np.random.default_rng(seed)
    perm = np.array([(zp[:, None] * zp[nb]).sum() / k / denom for zp in (rng.permutation(z) for _ in range(n_perm))])
    p = float((1 + np.sum(np.abs(perm) >= abs(I))) / (n_perm + 1))
    return dict(moran_I=I, moran_p=p, moran_E=-1 / (len(z) - 1))


# ---------------------------------------------------------------- floresta causal --
def lgbm_params(seed=0, n_jobs=-1, **kw):
    p = dict(n_estimators=400, learning_rate=0.05, num_leaves=31, min_child_samples=20, subsample=0.8,
             subsample_freq=1, colsample_bytree=0.8, verbose=-1, random_state=seed, n_jobs=n_jobs)
    p.update(kw)
    return p


def orthogonal_ate(theta, y_res, t_res, X, seed=0, cv=5, lgbm=None, floor=0.05):
    """Escore de Neyman para E[θ(X)] no modelo parcialmente linear com tratamento contínuo:
    ψ = θ(X) + T̃·(Ỹ − θ(X)·T̃)/σ²(X), com σ²(X) = E[T̃²|X] ajustado por LightGBM com
    validação cruzada e limitado por baixo (floor × média de T̃²) — H15."""
    from lightgbm import LGBMRegressor
    from sklearn.model_selection import KFold

    s2 = np.empty_like(t_res)
    for tr, te in KFold(cv, shuffle=True, random_state=seed).split(X):
        s2[te] = LGBMRegressor(**(lgbm or lgbm_params(seed))).fit(X[tr], t_res[tr] ** 2).predict(X[te])
    s2 = np.maximum(s2, floor * np.mean(t_res ** 2))
    psi = theta + t_res * (y_res - theta * t_res) / s2
    return float(psi.mean()), float(psi.std(ddof=1) / np.sqrt(len(psi)))


def fit_causal_forest(Y, T, X, *, n_trees=2000, min_leaf=15, cv=5, seed=0, n_jobs=-1, alpha=0.05,
                      lgbm=None, xy=None, extras=True):
    """CausalForestDML (EconML) com nuisances LightGBM (Sec. 3.5).

    Retorna (resultado, cate). ATE = média das CATEs (Eq. 8); IC = ATE ± z·SE (Eq. 9), com SE do
    escore ortogonal. Também guarda o SE do `ate_inference` do EconML para comparação.
    """
    from econml.dml import CausalForestDML
    from lightgbm import LGBMRegressor

    lg = lgbm or lgbm_params(seed, n_jobs)
    est = CausalForestDML(model_y=LGBMRegressor(**lg), model_t=LGBMRegressor(**lg), discrete_treatment=False,
                          n_estimators=n_trees, min_samples_leaf=min_leaf, cv=cv, random_state=seed,
                          n_jobs=n_jobs, inference=True)
    t0 = time.time()
    est.fit(Y, T, X=X, cache_values=True)
    cate = np.ravel(est.effect(X))
    z = stats.norm.ppf(1 - alpha / 2)
    res = dict(n=int(len(Y)), ate=float(cate.mean()), cate_sd=float(cate.std()))
    y_res = t_res = None
    try:
        rr = est.residuals_
        y_res, t_res = np.ravel(rr[0]), np.ravel(rr[1])
        res["t_resid_ratio"] = float(t_res.std() / T.std())      # variação residual relativa
        res["sd_t_res"] = float(t_res.std(ddof=1))                # SD(T̃) da Tabela S3
        res["ate_dr"], res["se"] = orthogonal_ate(cate, y_res, t_res, X, seed=seed, cv=cv, lgbm=lg)
    except Exception as ex:                                       # pragma: no cover
        res["erro_residuos"] = str(ex)[:200]
    try:
        inf = est.ate_inference(X=X)
        res["se_econml"] = float(np.ravel(inf.stderr_mean)[0])
    except Exception as ex:                                       # pragma: no cover
        res["erro_ate_inference"] = str(ex)[:200]
    se = res.get("se_econml", res.get("se", np.nan))             # H15: SE do EconML reproduz o "±" do artigo
    res.update(se_usado=float(se), half_width=float(z * se), ci_low=float(res["ate"] - z * se),
               ci_high=float(res["ate"] + z * se))
    res["significativo"] = bool(res["ci_low"] > 0 or res["ci_high"] < 0)
    if extras:
        if y_res is not None and xy is not None:
            try:
                res.update(morans_i(xy, y_res - cate * t_res, seed=seed))   # resíduo ortogonal do desfecho
            except Exception as ex:                                       # pragma: no cover
                res["erro_moran"] = str(ex)[:200]
        try:                                                              # confundimento não observado
            res["robustness_value"] = float(est.robustness_value(alpha=alpha))
        except Exception as ex:
            res["erro_robustez"] = str(ex)[:200]
    res["segundos"] = round(time.time() - t0, 1)
    return res, cate
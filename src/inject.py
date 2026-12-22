"""Phase 7 detection-rate measurement: PSF injection + matched-filter detector.

We cannot rerun IPAC's alert pipeline, so alert-stream recall is measured in
two linked steps (docs/plan.md Phase 7, docs/detection_rate.md):

1. ``recall_ours(mag)`` — inject fake PSF flashes into real ZTF difference
   images (``scimrefdiffimg``) using the image's own PSF model
   (``diffimgpsf``, a sum-normalised 25x25 stamp) scaled with the header
   zero point ``MAGZP``, then run our own detector on the injected image.
2. ``f_alert(mag)`` — on the same *un-injected* images, run our detector and
   find what fraction of our real, isolated, point-like detections also
   appear in the public alert stream (tuning nights only, see the blind
   rule in ``blind.py``).

Then ``recall_alert = recall_ours * f_alert``, under the assumptions stated
in docs/detection_rate.md.

Detector (deliberately simple and documented)
---------------------------------------------
Matched filter with the image PSF: for a sum-normalised PSF stamp ``P`` the
flux estimate at each pixel is ``sum(P*D)/sum(P**2)`` (``scipy`` FFT
correlation of the difference image ``D`` with ``P``).  The noise on that
flux estimate is measured empirically from the matched-filter image itself
(``1.4826 * MAD``), which absorbs correlated noise and residual structure
that a per-pixel sigma would miss.  A detection is a local maximum of the
matched-filter S/N image with S/N >= 5, at least ``edge_margin`` pixels from
every edge, on unmasked pixels.  Shape (FWHM, elongation) is measured from
second moments on a stamp around each peak and converted to a FWHM; the
point-like test mirrors the amended preregistration C5 window
(0.6-1.6 x the PSF FWHM, elong <= 1.5), with the PSF FWHM measured the same
way from the PSF stamp itself, so the test is self-calibrating per image.

Magnitudes use ``mag = MAGZP - 2.5*log10(flux)`` with ``MAGZP`` from the
difference-image header; injected fluxes use the inverse relation, so a
perfect recovery in the synthetic test recovers the injected magnitude
exactly (src/test_inject.py).

IRSA downloads follow the layout at
https://irsa.ipac.caltech.edu/docs/program_interface/ztf_api.html :
``/ibe/data/ztf/products/sci/<YYYY>/<MMDD>/<fracday>/ztf_<filefracday>_
<field:06d>_<filtercode>_c<ccdid:02d>_o_q<qid>_<product>`` where
``filefracday`` is the 14-character ``YYYYMMDDfffff f`` stem carried by the
alerts' ``pdiffimfilename``.  Requests carry the project user agent, are
paced to <= 2/s globally, serialised, and retried with backoff (IRSA
answers bursts with sporadic 503s; a retry after a pause succeeds).
"""
from __future__ import annotations

import re
import threading
import time
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from scipy import ndimage, signal

USER_AGENT = "palomar-now research (github.com/abilliontokens/palomar-now)"
IRSA_BASE = "https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci"
PRODUCTS = ("scimrefdiffimg.fits.fz", "diffimgpsf.fits", "mskimg.fits")

# ---------------------------------------------------------------------------
# IRSA naming / downloads
# ---------------------------------------------------------------------------

_PDIFF_RE = re.compile(
r"ztf_(?P<filefracday>\d{14})_(?P<field>\d{6})_(?P<filter>[a-z]{2})"
    r"_c(?P<ccdid>\d\d)_o_q(?P<qid>\d)_scimrefdiffimg\.fits$"
)


def parse_pdiffimfilename(name: str) -> dict:
    """Parse an alert ``pdiffimfilename`` into its IRSA path components."""
    m = _PDIFF_RE.search(str(name))
    if m is None:
        raise ValueError(f"not a ZTF scimrefdiffimg filename: {name!r}")
    ffd = m.group("filefracday")
    return {
        "filefracday": ffd,
        "year": ffd[0:4],
        "mmdd": ffd[4:8],
        "fracday": ffd[8:14],
        "field": int(m.group("field")),
        "filtercode": m.group("filter"),
        "ccdid": int(m.group("ccdid")),
        "qid": int(m.group("qid")),
    }


def product_url(parts: dict, product: str) -> str:
    stem = (
        f"ztf_{parts['filefracday']}_{parts['field']:06d}_{parts['filtercode']}"
        f"_c{parts['ccdid']:02d}_o_q{parts['qid']}_{product}"
    )
    return f"{IRSA_BASE}/{parts['year']}/{parts['mmdd']}/{parts['fracday']}/{stem}"


class _RateLimiter:
    """Process-wide pacing: IRSA asks for <= 2 requests/s."""

    def __init__(self, min_interval_s: float = 0.6):
        self.min_interval_s = min_interval_s
        self._lock = threading.Lock()
        self._next = 0.0

    def wait(self) -> None:
        with self._lock:
            now = time.monotonic()
            start = max(now, self._next)
            self._next = start + self.min_interval_s
        delay = start - time.monotonic()
        if delay > 0:
            time.sleep(delay)


_rate_limiter = _RateLimiter()


def download_product(parts: dict, product: str, dest: Path, *,
                     session=None, max_tries: int = 10) -> Path:
    """Download one IRSA product to ``dest`` (skip if already a valid FITS).

    Retries with exponential backoff on 429/5xx (IRSA returns sporadic 503
    bodies under load; the 245-byte HTML error page is the tell, so a
    download is only accepted if the file starts with a FITS ``SIMPLE``
    card or, for fpack ``.fz``, validates in astropy on read by the caller —
    here we accept any payload that is not the known HTML error page and
    has the expected minimum size).
    """
    dest = Path(dest)
    if dest.exists() and dest.stat().st_size > 1000 and _looks_fits(dest):
        return dest
    if session is None:
        import requests
        session = requests.Session()
    url = product_url(parts, product)
    dest.parent.mkdir(parents=True, exist_ok=True)
    last_err: Exception | None = None
    for attempt in range(max_tries):
        _rate_limiter.wait()
        try:
            with session.get(url, headers={"User-Agent": USER_AGENT},
                             stream=True, timeout=120) as r:
                if r.status_code in (429, 500, 502, 503, 504):
                    raise RuntimeError(f"HTTP {r.status_code}")
                r.raise_for_status()
                tmp = dest.with_suffix(dest.suffix + ".part")
                with open(tmp, "wb") as fh:
                    for chunk in r.iter_content(1 << 20):
                        fh.write(chunk)
            if _looks_fits(tmp):
                tmp.replace(dest)
                return dest
            tmp.unlink(missing_ok=True)
            raise RuntimeError("download payload is not FITS (IRSA error page?)")
        except Exception as exc:  # retry with backoff; IRSA 503s are transient
            last_err = exc
            time.sleep(min(5.0 * 2 ** attempt, 90.0))
    raise RuntimeError(f"failed to download {url} after {max_tries} tries: {last_err}")


def _looks_fits(path: Path) -> bool:
    try:
        with open(path, "rb") as fh:
            head = fh.read(2880)
    except OSError:
        return False
    return b"SIMPLE" in head[:80] or b"XTENSION" in head[:80]


# ---------------------------------------------------------------------------
# PSF, flux/magnitude, injection
# ---------------------------------------------------------------------------

def load_psf(path) -> np.ndarray:
    """Load a diffimgpsf stamp and normalise it to sum 1."""
    from astropy.io import fits
    with fits.open(path) as hdul:
        psf = np.asarray(hdul[0].data, dtype=float)
    psf = np.nan_to_num(psf)
    total = psf.sum()
    if not np.isfinite(total) or total <= 0:
        raise ValueError(f"PSF in {path} sums to {total}")
    return psf / total


def flux_for_mag(mag: float, magzp: float) -> float:
    return float(10.0 ** (0.4 * (magzp - mag)))


def mag_for_flux(flux: float, magzp: float) -> float:
    return float(magzp - 2.5 * np.log10(flux)) if flux > 0 else np.inf


def inject_flashes(data: np.ndarray, psf: np.ndarray,
                   positions_xy: list[tuple[int, int]], fluxes: np.ndarray) -> np.ndarray:
    """Return a copy of ``data`` with ``flux * psf`` added at each (x, y).

    Positions are integer pixel coordinates (x = column, y = row); stamps
    that would run off the edge are clipped (callers keep injections away
    from edges, so clipping should never bite).  The PSF stamp is centred
    on the pixel, i.e. ``psf[cy, cx]`` lands on ``data[y, x]``.
    """
    out = np.array(data, dtype=float, copy=True)
    h, w = out.shape
    ph, pw = psf.shape
    cy, cx = ph // 2, pw // 2
    for (x, y), flux in zip(positions_xy, fluxes):
        y0, y1 = y - cy, y - cy + ph
        x0, x1 = x - cx, x - cx + pw
        sy0, sx0 = max(0, -y0), max(0, -x0)
        sy1, sx1 = ph - max(0, y1 - h), pw - max(0, x1 - w)
        out[max(y0, 0):min(y1, h), max(x0, 0):min(x1, w)] += \
            flux * psf[sy0:sy1, sx0:sx1]
    return out


def random_positions(rng: np.random.Generator, shape: tuple[int, int], n: int, *,
                     margin: int = 30, mask: np.ndarray | None = None,
                     avoid_xy: np.ndarray | None = None, avoid_radius: float = 20.0,
                     psf_half: int = 12, max_tries: int = 200) -> list[tuple[int, int]]:
    """``n`` random injection positions: off edges, unmasked stamp, and — when
    ``avoid_xy`` (existing bright detections) is given — at least
    ``avoid_radius`` px from any of them, so injections land on clean sky."""
    h, w = shape
    lo_x, hi_x = margin, w - 1 - margin
    lo_y, hi_y = margin, h - 1 - margin
    if hi_x <= lo_x or hi_y <= lo_y:
        raise ValueError("image smaller than injection margin")
    chosen: list[tuple[int, int]] = []
    tries = 0
    while len(chosen) < n and tries < max_tries * max(n, 1):
        tries += 1
        x = int(rng.integers(lo_x, hi_x + 1))
        y = int(rng.integers(lo_y, hi_y + 1))
        if mask is not None and mask[y - psf_half:y + psf_half + 1,
                                     x - psf_half:x + psf_half + 1].any():
            continue
        if avoid_xy is not None and len(avoid_xy):
            d2 = (avoid_xy[:, 0] - x) ** 2 + (avoid_xy[:, 1] - y) ** 2
            if d2.min() < avoid_radius ** 2:
                continue
        if any((cx - x) ** 2 + (cy - y) ** 2 < (2 * psf_half) ** 2 for cx, cy in chosen):
            continue
        chosen.append((x, y))
    if len(chosen) < n:
        raise RuntimeError(f"placed only {len(chosen)} of {n} injection positions")
    return chosen


# ---------------------------------------------------------------------------
# Detector
# ---------------------------------------------------------------------------

@dataclass
class Detection:
    x: float
    y: float
    flux: float
    snr: float
    mag: float
    fwhm_px: float
    elong: float


def psf_fwhm_px(psf: np.ndarray) -> float:
    """FWHM (px) of a PSF stamp, measured with the *same* thresholded-moment
    estimator the detector applies to detections (``_stamp_moments``), so the
    point-like window is a ratio against the PSF measured identically."""
    fwhm, _elong = _stamp_moments(psf)
    return float(fwhm)


def _stamp_moments(stamp: np.ndarray, peak: float | None = None) -> tuple[float, float]:
    """(fwhm_px, elong) from second moments above 20% of the peak.

    Thresholding at a fraction of the peak keeps sky noise across the stamp
    from inflating the moments (the failure mode of unthresholded moments on
    a large stamp); the same estimator on the PSF stamp itself gives the
    reference value, so the absolute scale cancels in the ratio.  ``peak``
    defaults to the stamp maximum; the detector passes the centre-pixel
    value so a noise spike elsewhere in the stamp cannot move the threshold.
    """
    stamp = np.nan_to_num(np.asarray(stamp, dtype=float))
    bg = np.median(stamp)
    if peak is None:
        peak = float(np.max(stamp))
    if not np.isfinite(peak) or peak <= bg:
        return np.nan, np.nan
    wgt = np.clip(stamp - (bg + 0.2 * (peak - bg)), 0.0, None)
    total = wgt.sum()
    if total <= 0:
        return np.nan, np.nan
    h, w = wgt.shape
    yy, xx = np.mgrid[0:h, 0:w]
    cx = (wgt * xx).sum() / total
    cy = (wgt * yy).sum() / total
    vxx = (wgt * (xx - cx) ** 2).sum() / total
    vyy = (wgt * (yy - cy) ** 2).sum() / total
    vxy = (wgt * (xx - cx) * (yy - cy)).sum() / total
    cov = np.array([[vxx, vxy], [vxy, vyy]])
    evals = np.linalg.eigvalsh(cov)
    evals = np.clip(evals, 0.0, None)
    fwhm = 2.354820045 * np.sqrt(max(evals.mean(), 0.0))
    elong = float(np.sqrt(evals[-1] / evals[0])) if evals[0] > 0 else np.inf
    return float(fwhm), float(elong)


def matched_filter(data: np.ndarray, psf: np.ndarray, *, mask: np.ndarray | None = None):
    """Flux-estimate and S/N images for PSF ``psf`` on difference image ``data``.

    Masked/non-finite pixels are replaced by 0 before filtering (the mask is
    applied again to peaks afterwards).  Returns ``(flux_img, snr_img)``.
    """
    img = np.nan_to_num(np.asarray(data, dtype=float))
    if mask is not None:
        img = np.where(mask, 0.0, img)
    denom = float((psf ** 2).sum())
    flux_img = signal.fftconvolve(img, psf[::-1, ::-1], mode="same") / denom
    med = np.median(flux_img)
    sigma = 1.4826 * np.median(np.abs(flux_img - med))
    if not np.isfinite(sigma) or sigma <= 0:
        raise ValueError("matched-filter noise estimate failed")
    return flux_img, (flux_img - med) / sigma, float(sigma)


def detect(data: np.ndarray, psf: np.ndarray, magzp: float, *,
           snr_min: float = 5.0, mask: np.ndarray | None = None,
           edge_margin: int = 25) -> list[Detection]:
    """Detect point sources on a difference image.  See module docstring."""
    flux_img, snr_img, _sigma = matched_filter(data, psf, mask=mask)
    h, w = data.shape
    # local maxima on a footprint comparable to the PSF core
    size = max(5, (int(round(2 * psf_fwhm_px(psf))) | 1))
    local_max = snr_img == ndimage.maximum_filter(snr_img, size=size, mode="nearest")
    cand = np.argwhere(local_max & (snr_img >= snr_min))
    detections: list[Detection] = []
    stamp_half = max(psf.shape) // 2
    for y, x in cand:
        if x < edge_margin or y < edge_margin or x >= w - edge_margin or y >= h - edge_margin:
            continue
        if mask is not None and mask[y, x]:
            continue
        stamp = np.asarray(data, dtype=float)[
            max(y - stamp_half, 0):y + stamp_half + 1,
            max(x - stamp_half, 0):x + stamp_half + 1]
        fwhm, elong = _stamp_moments(stamp, peak=float(np.nan_to_num(data[y, x])))
        flux = float(flux_img[y, x])
        detections.append(Detection(
            x=float(x), y=float(y), flux=flux, snr=float(snr_img[y, x]),
            mag=mag_for_flux(flux, magzp) if flux > 0 else np.inf,
            fwhm_px=fwhm, elong=elong))
    detections.sort(key=lambda d: -d.snr)
    return detections


def pointlike(d: Detection, psf_fwhm: float) -> bool:
    """Amended C5 window (preregistration Amendment 1) against the PSF FWHM."""
    return (0.6 * psf_fwhm <= d.fwhm_px <= 1.6 * psf_fwhm) and d.elong <= 1.5


def match_injected(detections: list[Detection],
                   positions_xy: list[tuple[int, int]], *,
                   radius_px: float = 3.0) -> np.ndarray:
    """Boolean per injection: a detection within ``radius_px`` of the position."""
    hit = np.zeros(len(positions_xy), dtype=bool)
    if not detections:
        return hit
    det_xy = np.array([(d.x, d.y) for d in detections])
    for i, (x, y) in enumerate(positions_xy):
        d2 = (det_xy[:, 0] - x) ** 2 + (det_xy[:, 1] - y) ** 2
        hit[i] = bool(d2.min() < radius_px ** 2)
    return hit


# ---------------------------------------------------------------------------
# Image loading
# ---------------------------------------------------------------------------

@dataclass
class DiffImage:
    data: np.ndarray
    psf: np.ndarray
    magzp: float
    mask: np.ndarray | None
    wcs: object = None
    header: dict = field(default_factory=dict)
    msk_raw: np.ndarray | None = None


def load_diff_image(diff_path, psf_path, mask_path=None) -> DiffImage:
    """Load scimrefdiffimg (+ PSF, optional mask).

    The mask is the ZTF ``mskimg`` bitmask restricted to *contaminated*
    pixels: per the ZTF Explanatory Supplement §10.3, bits 1 and 11
    ("contains SExtractor detection" / "contains PSF-extracted source
    position", value 2050) mark clean pixels containing source signal and
    must NOT be treated as bad — zeroing them kills exactly the real
    detections we want to match to alerts.  The contaminated set is bits
    0, 2-10 and 12 (value 6141), plus non-finite pixels.  The raw bitmask is
    kept on the returned object so analyses can stratify by centre-pixel bits."""
    from astropy.io import fits
    from astropy.wcs import WCS
    with fits.open(diff_path) as hdul:
        # scimrefdiffimg.fits.fz: empty PRIMARY + one CompImageHDU (the SCI
        # extension is not reliably named across releases) — take the first
        # 2-D data extension.
        sci = next(e for e in hdul[1:] if getattr(e, "data", None) is not None
                   and np.ndim(e.data) == 2)
        data = np.asarray(sci.data, dtype=float)
        header = dict(sci.header)
        wcs = WCS(sci.header)
    magzp = float(header["MAGZP"])
    mask = None
    msk_raw = None
    if mask_path is not None and Path(mask_path).exists():
        with fits.open(mask_path) as hdul:
            m = np.asarray(hdul[0].data)
        mask = (m & 6141) != 0  # contaminated bits per ZTF ES §10.3 (excl. source bits 1, 11)
        msk_raw = m if m.shape == data.shape else None
        if msk_raw is None:  # tolerate a trimmed mask by ignoring it
            mask = None
        else:
            mask |= ~np.isfinite(data)
    else:
        mask = ~np.isfinite(data)
    return DiffImage(data=data, psf=load_psf(psf_path), magzp=magzp,
                     mask=mask, wcs=wcs, header=header,
                     msk_raw=msk_raw)

# ---------------------------------------------------------------------------
# Runner: sample selection (tuning nights only) + measurement
# ---------------------------------------------------------------------------

def build_sample_frame(root: Path) -> "pd.DataFrame":  # noqa: F821 - pd imported lazily
    """One row per candidate image pid on tuning nights, with IRSA metadata,
    coverage fractions, the alert-stream ``pdiffimfilename`` (for the IRSA
    path) and a shadow class.  Candidate-level alert data are only ever
    read for tuning nights here (blind rule)."""
    import pandas as pd
    import pyarrow.parquet as pq
    import blind
    import coverage as coverage_mod

    alerts_dir = root / "data" / "alerts"
    nights = sorted(d for d in (p.name for p in alerts_dir.iterdir() if p.is_dir())
                    if blind.is_tuning(d))
    frames = []
    fnames = {}
    for night in nights:
        oneoff = alerts_dir / night / "oneoff.parquet"
        if not oneoff.exists():
            continue
        t = pq.read_table(oneoff, columns=["pid", "pdiffimfilename", "fid"])
        df = t.to_pandas()
        df["night"] = night
        frames.append(df.drop_duplicates("pid"))
    if not frames:
        raise RuntimeError("no tuning-night oneoff tables found")
    cand = pd.concat(frames, ignore_index=True)
    fnames = dict(zip(cand["pid"], cand["pdiffimfilename"]))
    cand_pids = set(cand["pid"].unique())
    # IRSA meta: stream year-month files, keep candidate pids only
    meta_dir = root / "data" / "irsa_meta"
    cols = ["pid", "fid", "obsjd", "exptime", "seeing", "maglimit", "infobits",
            "ra1", "dec1", "ra2", "dec2", "ra3", "dec3", "ra4", "dec4"]
    kept = []
    for f in sorted(meta_dir.glob("*.parquet")):
        t = pq.read_table(f, columns=cols)
        d = t.to_pandas()
        d = d[d["pid"].isin(cand_pids)]
        if len(d):
            kept.append(d)
    irsa = pd.concat(kept, ignore_index=True).drop_duplicates("pid")
    merged = cand.merge(irsa, on="pid", suffixes=("", "_irsa"), how="inner")
    merged = merged[merged["infobits"] == 0]
    merged = merged[np.isfinite(merged["maglimit"]) & np.isfinite(merged["obsjd"])]
    cov = coverage_mod.compute_coverage(merged)
    out = merged.merge(cov[["pid"] + [c for c in cov.columns if c.startswith("frac_")]],
                       on="pid", how="left")
    out["pdiffimfilename"] = out["pid"].map(fnames)
    from astropy.time import Time
    out["year"] = pd.DatetimeIndex(Time(out["obsjd"].to_numpy(), format="jd").to_datetime()).year
    def shadow_class(row):
        if row.get("frac_dfs_42164", 0) >= 0.9:
            return "dfs"
        if row.get("frac_umbra_42164", 0) > 0:
            return "umbra_partial"
        return "out"
    out["shadow_class"] = out.apply(shadow_class, axis=1)
    return out.reset_index(drop=True)


def stratified_sample(frame: "pd.DataFrame", *, target: int = 400, seed: int = 20261222):
    """Stratified random sample spanning shadow class x filter x year, with
    the DFS and partial-umbra classes oversampled (they are rare)."""
    import pandas as pd
    rng = np.random.default_rng(seed)
    alloc = {"dfs": 0.25, "umbra_partial": 0.25, "out": 0.50}
    parts = []
    for cls, frac in alloc.items():
        sub = frame[frame["shadow_class"] == cls]
        k = min(int(round(target * frac)), len(sub))
        if k <= 0:
            continue
        # stratify within class by fid x year where possible
        taken = []
        groups = {(f, y): g for (f, y), g in sub.groupby(["fid", "year"])}
        keys = list(groups)
        rng.shuffle(keys)
        per = max(1, k // max(len(keys), 1))
        for key in keys:
            g = groups[key]
            take = min(per, len(g))
            taken.append(g.iloc[rng.choice(len(g), size=take, replace=False)])
        joined = pd.concat(taken) if taken else sub.iloc[:0]
        if len(joined) < k:  # top up randomly from the remainder
            rest = sub.drop(index=joined.index)
            joined = pd.concat([joined, rest.iloc[
                rng.choice(len(rest), size=min(k - len(joined), len(rest)), replace=False)]])
        parts.append(joined.iloc[:k])

    return pd.concat(parts, ignore_index=True).sample(frac=1.0, random_state=seed)


def alerts_for_pid(root: Path, night: str, pid: int):
    """All kept oneoff-table alerts of one pid on one tuning night.

    Returns (ra, dec, magpsf, ndethist, isdiffpos_ok) arrays for *every*
    row of that pid in the oneoff table (positive ``ndethist <= 2`` kept
    completely by the streamer, plus the 1% hash sample).  The caller
    restricts to positive ``ndethist == 1`` for the primary comparison and
    uses ``ndethist >= 2`` matches to flag known-repeat positions.
    """
    import pyarrow.parquet as pq
    path = root / "data" / "alerts" / str(night) / "oneoff.parquet"
    t = pq.read_table(path, columns=["pid", "ra", "dec", "magpsf", "ndethist", "isdiffpos"])
    df = t.to_pandas()
    df = df[df["pid"] == pid]
    ok = df["isdiffpos"].astype(str).str.lower().isin({"t", "1", "1.0", "true"}).to_numpy()
    return (df["ra"].to_numpy(), df["dec"].to_numpy(), df["magpsf"].to_numpy(),
            df["ndethist"].to_numpy(), ok)


def _unit(ra_deg, dec_deg):
    ra, dec = np.radians(ra_deg), np.radians(dec_deg)
    return np.column_stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)])


def process_image(row, root: Path, scratch: Path, *, n_inj_per_bin: int = 4,
                  mag_bins: np.ndarray | None = None, seed: int = 0):
    """Inject + detect on one image; also detect on the un-injected image and
    match to alerts.  Returns (injections_df, detections_df)."""
    import pandas as pd
    if mag_bins is None:
        mag_bins = np.arange(15.0, 21.51, 0.5)
    parts = parse_pdiffimfilename(row["pdiffimfilename"])
    pid = int(row["pid"])
    imgdir = scratch / f"pid{pid}"
    imgdir.mkdir(parents=True, exist_ok=True)
    diff_p = imgdir / "scimrefdiffimg.fits.fz"
    psf_p = imgdir / "diffimgpsf.fits"
    msk_p = imgdir / "mskimg.fits"
    import requests
    session = requests.Session()
    download_product(parts, "diffimgpsf.fits", psf_p, session=session)
    download_product(parts, "scimrefdiffimg.fits.fz", diff_p, session=session)
    try:
        download_product(parts, "mskimg.fits", msk_p, session=session)
    except RuntimeError:
        msk_p = None  # mask product unavailable; fall back to finite-pixel mask
    img = load_diff_image(diff_p, psf_p, msk_p if msk_p else None)
    rng = np.random.default_rng(seed + pid % 100000)
    maglimit = float(row["maglimit"])
    # (1) our detector on the real, un-injected image
    real = detect(img.data, img.psf, img.magzp, mask=img.mask)
    psf_fwhm = psf_fwhm_px(img.psf)
    # positions for injection: avoid bright real detections
    avoid = np.array([(d.x, d.y) for d in real if d.snr >= 8]) if real else None
    inj_mags, inj_pos = [], []
    for m in mag_bins:
        n = n_inj_per_bin
        pos = random_positions(rng, img.data.shape, n, margin=30, mask=img.mask,
                               avoid_xy=avoid, psf_half=img.psf.shape[0] // 2)
        inj_mags.extend([float(m)] * n)
        inj_pos.extend(pos)
    inj_mags = np.array(inj_mags)
    fluxes = np.array([flux_for_mag(m, img.magzp) for m in inj_mags])
    injected_data = inject_flashes(img.data, img.psf, inj_pos, fluxes)
    inj_dets = detect(injected_data, img.psf, img.magzp, mask=img.mask)
    hit = match_injected(inj_dets, inj_pos, radius_px=3.0)
    inj_rows = pd.DataFrame({
        "pid": pid, "night": str(row["night"]), "fid": row["fid"],
        "maglimit": maglimit, "shadow_class": row["shadow_class"],
        "frac_umbra_42164": row.get("frac_umbra_42164", np.nan),
        "frac_dfs_42164": row.get("frac_dfs_42164", np.nan),
        "mag_inj": inj_mags, "magzp": img.magzp, "x": [p[0] for p in inj_pos],
        "y": [p[1] for p in inj_pos], "detected": hit,
    })
    # (2) our real detections vs the alert stream of this pid
    ra_a, dec_a, mag_a, ndet_a, pos_a = alerts_for_pid(root, str(row["night"]), pid)
    det_rows = []
    sky_all = _unit(ra_a, dec_a) if len(ra_a) else None
    prim = pos_a & (ndet_a == 1)  # primary comparison set: positive ndethist==1
    sky_prim = _unit(ra_a[prim], dec_a[prim]) if prim.any() else None
    mag_prim = mag_a[prim]
    for d in real:
        r = {"pid": pid, "night": str(row["night"]), "fid": row["fid"],
             "maglimit": maglimit, "shadow_class": row["shadow_class"],
             "frac_umbra_42164": row.get("frac_umbra_42164", np.nan),
             "frac_dfs_42164": row.get("frac_dfs_42164", np.nan),
             "x": d.x, "y": d.y, "flux": d.flux, "snr": d.snr, "mag": d.mag,
             "fwhm_px": d.fwhm_px, "elong": d.elong, "psf_fwhm_px": psf_fwhm,
             "pointlike": pointlike(d, psf_fwhm),
             "msk_centre": int(img.msk_raw[int(d.y), int(d.x)]) if img.msk_raw is not None else -1,
             "in_alerts": False, "alert_magpsf": np.nan, "alert_sep_arcsec": np.nan,
             "alert_ndethist_nearest": np.nan, "alert_sep_any_arcsec": np.nan}
        if img.wcs is not None and sky_all is not None:
            ra, dec = img.wcs.pixel_to_world_values(d.x, d.y)
            u = _unit(np.atleast_1d(ra), np.atleast_1d(dec))[0]
            cossep = np.clip(sky_all @ u, -1, 1)
            j = int(np.argmax(cossep))
            r["alert_ndethist_nearest"] = float(ndet_a[j])
            r["alert_sep_any_arcsec"] = float(np.degrees(np.arccos(cossep[j])) * 3600.0)
            if sky_prim is not None:
                cossep_p = np.clip(sky_prim @ u, -1, 1)
                jp = int(np.argmax(cossep_p))
                sep = float(np.degrees(np.arccos(cossep_p[jp])) * 3600.0)
                r["alert_sep_arcsec"] = sep
                if sep <= 2.0:
                    r["in_alerts"] = True
                    r["alert_magpsf"] = float(mag_prim[jp])
        det_rows.append(r)
    det_df = pd.DataFrame(det_rows)
    # isolation (per image): no other >=5-sigma detection within 10 px
    if len(det_df):
        xy = det_df[["x", "y"]].to_numpy()
        iso = np.ones(len(det_df), dtype=bool)
        for i in range(len(det_df)):
            d2 = ((xy - xy[i]) ** 2).sum(axis=1)
            d2[i] = np.inf
            iso[i] = d2.min() >= 100.0
        det_df["isolated"] = iso
    return inj_rows, det_df

# ---------------------------------------------------------------------------
# Unbiased f_alert from the 1% alert sample (sample.parquet)
# ---------------------------------------------------------------------------

SAMPLE_FRACTION = 0.01  # crc32(str(candid)) % 100 == 0 hash sample of all alerts


def load_sample_alerts(root: Path, night: str, pids: set | None = None):
    """Positive alerts of the given pids from one night's ``sample.parquet``.

    Returns a DataFrame with columns pid, x, y (0-indexed pixels: alert
    ``xpos``/``ypos`` are 1-indexed FITS-style, so subtract 1), magpsf,
    ndethist.  The sample is an unbiased 1% of *all* public alerts (every
    ndethist, positive and negative); restricting to ``isdiffpos`` positive
    here keeps the comparison to the positive flashes our detector finds.
    """
    import pandas as pd
    import pyarrow.parquet as pq
    path = root / "data" / "alerts" / str(night) / "sample.parquet"
    t = pq.read_table(path, columns=["pid", "xpos", "ypos", "magpsf",
                                     "ndethist", "isdiffpos"])
    df = t.to_pandas()
    if pids is not None:
        df = df[df["pid"].isin(pids)]
    ok = df["isdiffpos"].astype(str).str.lower().isin({"t", "1", "1.0", "true"})
    df = df[ok]
    return pd.DataFrame({
        "pid": df["pid"].to_numpy(),
        "x": df["xpos"].to_numpy(dtype=float) - 1.0,
        "y": df["ypos"].to_numpy(dtype=float) - 1.0,
        "magpsf": df["magpsf"].to_numpy(dtype=float),
        "ndethist": df["ndethist"].to_numpy(),
    })


def match_sample_alerts(dets, alerts, *, radius_px: float = 2.0) -> np.ndarray:
    """Boolean per detection: a same-pid sample alert within ``radius_px``.

    Pixel-space matching (2 px ≈ 2.02″ at ZTF's 1.01″/px), equivalent to the
    2″ sky match used for the oneoff table but without needing the WCS,
    which is not stored in the detections table.
    """
    from scipy.spatial import cKDTree
    hit = np.zeros(len(dets), dtype=bool)
    if len(dets) == 0 or len(alerts) == 0:
        return hit
    det_pid = dets["pid"].to_numpy()
    det_xy = dets[["x", "y"]].to_numpy(dtype=float)
    for pid, g in alerts.groupby("pid"):
        idx = np.flatnonzero(det_pid == pid)
        if len(idx) == 0:
            continue
        tree = cKDTree(g[["x", "y"]].to_numpy(dtype=float))
        dist, _ = tree.query(det_xy[idx], k=1)
        hit[idx] = dist <= radius_px
    return hit


def f_alert_from_sample(dets, matched: np.ndarray, group_cols: list[str], *,
                        sample_fraction: float = SAMPLE_FRACTION) -> "pd.DataFrame":  # noqa: F821
    """Per-group ``f_alert = matched_sample / sample_fraction / n_dets``.

    ``matched`` counts sample alerts (the unbiased 1% hash sample), so the
    estimated total matched in the full stream is ``matched / 0.01``.  The
    interval is the exact Poisson (Garwood) interval on the sampled count,
    scaled by the same factor — with ~1% sampling the Poisson term dominates
    any binomial term.  Returns columns group_cols + n_dets, k_sample,
    f_alert, f_lo, f_hi.
    """
    import pandas as pd
    from scipy import stats
    d = dets.copy()
    d["_matched"] = np.asarray(matched, dtype=bool)
    rows = []
    for keys, g in d.groupby(group_cols, dropna=False):
        if not isinstance(keys, tuple):
            keys = (keys,)
        n = len(g); k = int(g["_matched"].sum())
        scale = 1.0 / (sample_fraction * max(n, 1))
        lo_k = 0.5 * stats.chi2.ppf(0.025, 2 * k) if k > 0 else 0.0
        hi_k = 0.5 * stats.chi2.ppf(0.975, 2 * (k + 1))
        row = dict(zip(group_cols, keys))
        row.update(n_dets=n, k_sample=k, f_alert=k * scale,
                   f_lo=float(lo_k * scale), f_hi=float(hi_k * scale))
        rows.append(row)
    return pd.DataFrame(rows)

# ---------------------------------------------------------------------------
# Known asteroids as natural injections (SkyBoT x alert stream recall)
# ---------------------------------------------------------------------------

SKYBOT_URL = "https://ssp.imcce.fr/webservices/skybot/api/conesearch.php"
_skybot_limiter = _RateLimiter(1.05)  # <= 1 request/s
# Mean asteroid colours (stated assumption): (g-r) = 0.65 (mean main-belt
# colour, Ivezic et al.) with (V-r) = +0.35, hence (V-g) = -0.30.  So
# m_g = V + 0.30 and m_r = V - 0.35.  Object-to-object scatter ~0.2 mag is a
# systematic on the converted magnitudes (docs/detection_rate.md).
V_MINUS_BAND = {1: -0.30, 2: 0.35}  # fid 1 = ZTF g, fid 2 = ZTF r


def _sexagesimal_to_deg(s: str, *, hours: bool = False) -> float:
    parts = str(s).strip().split()
    sign = -1.0 if parts and parts[0].startswith("-") else 1.0
    vals = [abs(float(p)) for p in parts]
    while len(vals) < 3:
        vals.append(0.0)
    deg = vals[0] + vals[1] / 60.0 + vals[2] / 3600.0
    return sign * deg * (15.0 if hours else 1.0)


def parse_skybot_text(text: str):
    """Parse SkyBoT ``mime=text, output=basic`` pipe output into a DataFrame."""
    import pandas as pd
    rows = []
    for line in str(text).splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        f = [x.strip() for x in line.split("|")]
        if len(f) < 11:
            continue
        try:
            ra = _sexagesimal_to_deg(f[2], hours=True) % 360.0
            dec = _sexagesimal_to_deg(f[3])
            vmag = float(f[5]) if f[5] not in ("", "-") else np.nan
            err = float(f[6]) if f[6] not in ("", "-") else np.nan
            dra = float(f[8]) if f[8] not in ("", "-") else np.nan
            ddec = float(f[9]) if f[9] not in ("", "-") else np.nan
        except ValueError:
            continue
        rows.append(dict(num=f[0], name=f[1], ra_deg=ra, dec_deg=dec,
                         skybot_class=f[4], vmag=vmag, err_arcsec=err,
                         rate_ra_as_h=dra, rate_dec_as_h=ddec,
                         rate_as_h=float(np.hypot(dra, ddec)) if np.isfinite(dra) and np.isfinite(ddec) else np.nan,
                         dist_au=float(f[10]) if f[10] not in ("", "-") else np.nan))
    return pd.DataFrame(rows)


def skybot_conesearch(ra_deg: float, dec_deg: float, radius_arcsec: float,
                      jd_mid: float, *, observer: str = "I41",
                      session=None, max_tries: int = 6) -> str:
    """One SkyBoT cone search (asteroids only, basic output, text mime).

    Paced to <= 1 request/s.  Returns the raw text (empty on no objects).
    """
    if session is None:
        import requests
        session = requests.Session()
    params = {
        "-ep": repr(float(jd_mid)), "-ra": repr(float(ra_deg) % 360.0),
        "-dec": repr(float(dec_deg)), "-rs": repr(float(radius_arcsec)),
        "-mime": "text", "-output": "basic", "-observer": observer,
        "-filter": "0", "-objFilter": "100", "-from": "palomar-now",
    }
    last = None
    for attempt in range(max_tries):
        _skybot_limiter.wait()
        try:
            r = session.get(SKYBOT_URL, params=params,
                            headers={"User-Agent": USER_AGENT}, timeout=180)
            if r.status_code == 204:
                return ""
            r.raise_for_status()
            if "# Flag: 1" not in r.text and "Flag:" in r.text[:200]:
                raise RuntimeError(f"SkyBoT error response: {r.text[:200]!r}")
            return r.text
        except Exception as exc:
            last = exc
            time.sleep(min(5.0 * 2 ** attempt, 60.0))
    raise RuntimeError(f"SkyBoT query failed after {max_tries} tries: {last}")


def _unit_vec(ra_deg, dec_deg):
    ra, dec = np.radians(np.asarray(ra_deg, dtype=float)), np.radians(np.asarray(dec_deg, dtype=float))
    return np.stack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)], axis=-1)


def quadrant_centre_radius(corners_ra, corners_dec):
    """(centre RA/Dec deg, radius arcsec covering the quadrant + 5%)."""
    u = _unit_vec(corners_ra, corners_dec)
    c = u.mean(axis=0); c = c / np.linalg.norm(c)
    ra = float(np.degrees(np.arctan2(c[1], c[0])) % 360.0)
    dec = float(np.degrees(np.arcsin(np.clip(c[2], -1, 1))))
    rmax = float(np.degrees(np.arccos(np.clip(u @ c, -1, 1)).max()))
    return ra, dec, (rmax * 1.05 + 0.02) * 3600.0


def edge_distance_arcsec(ra_deg, dec_deg, corners_ra, corners_dec):
    """Signed angular distance (arcsec) to the nearest quadrant edge.

    Positive inside.  Corner order must loop around the quadrant
    (IRSA ra1..dec4 order 1-2-3-4 does).  Sign is referenced to the
    quadrant centre, so this is a convex-spherical-quadrilateral test.
    """
    u = _unit_vec(corners_ra, corners_dec)  # (4,3)
    centre = u.mean(axis=0); centre /= np.linalg.norm(centre)
    p = _unit_vec(np.atleast_1d(ra_deg), np.atleast_1d(dec_deg))  # (N,3)
    dists = []
    for i in range(4):
        a, b = u[i], u[(i + 1) % 4]
        n = np.cross(a, b); n = n / np.linalg.norm(n)
        s_centre = np.sign(n @ centre) or 1.0
        dists.append(np.degrees(np.arcsin(np.clip(s_centre * (p @ n), -1, 1))) * 3600.0)
    return np.min(np.stack(dists, axis=1), axis=1)


def v_to_ztf_band(vmag: np.ndarray, fid: int) -> np.ndarray:
    """V -> ZTF band magnitude with the stated mean colours (module consts)."""
    if int(fid) not in V_MINUS_BAND:
        raise ValueError(f"no V-to-band colour for fid {fid}")
    return np.asarray(vmag, dtype=float) - V_MINUS_BAND[int(fid)]


def alerts_for_asteroids(root: Path, night: str, pids: set):
    """Oneoff-table alerts (any ndethist) for pids on one tuning night."""
    import pyarrow.parquet as pq
    path = root / "data" / "alerts" / str(night) / "oneoff.parquet"
    cols = ["pid", "ra", "dec", "magpsf", "ndethist", "isdiffpos",
            "ssnamenr", "ssdistnr", "nbad", "xpos", "ypos"]
    t = pq.read_table(path, columns=cols).to_pandas()
    t = t[t["pid"].isin(pids)]
    t["isdiffpos_ok"] = t["isdiffpos"].astype(str).str.lower().isin(
        {"t", "1", "1.0", "true"})
    return t


def match_asteroids(objects, alerts, *, radius_arcsec: float = 3.0):
    """Match predicted objects to positive alerts of the same pid.

    A match is a positive (isdiffpos) alert within ``radius_arcsec`` of the
    predicted position, or an alert whose ``ssnamenr`` equals the object
    name (normalised: whitespace removed, upper-cased) — the name path
    rescues fast movers whose trail centroid sits >3″ from the
    mid-exposure prediction.  Returns a copy of ``objects`` with match
    columns added.
    """
    out = objects.copy()
    out["matched"] = False
    out["alert_sep_arcsec"] = np.nan
    out["alert_magpsf"] = np.nan
    out["alert_ndethist"] = np.nan
    out["alert_name_match"] = False
    out["alert_nbad"] = np.nan
    if len(out) == 0 or len(alerts) == 0:
        return out
    pos = alerts[alerts["isdiffpos_ok"]].copy()
    if len(pos) == 0:
        return out
    pos["_ssname_norm"] = pos["ssnamenr"].astype(str).str.replace(r"\s+", "", regex=True).str.upper()
    obj_u = _unit_vec(out["ra_deg"].to_numpy(), out["dec_deg"].to_numpy())
    for pid, g in pos.groupby("pid"):
        idx = np.flatnonzero(out["pid"].to_numpy() == pid)
        if len(idx) == 0:
            continue
        au = _unit_vec(g["ra"].to_numpy(float), g["dec"].to_numpy(float))
        cossep = np.clip(obj_u[idx] @ au.T, -1, 1)
        j = np.argmax(cossep, axis=1)
        sep = np.degrees(np.arccos(cossep[np.arange(len(idx)), j])) * 3600.0
        name_norm = out["name"].astype(str).str.replace(r"\s+", "", regex=True).str.upper().to_numpy()
        g_names = g["_ssname_norm"].to_numpy()
        # name match: any alert of this pid carrying the object designation
        name_hit = np.array([n in set(g_names) for n in name_norm[idx]])
        hit = (sep <= radius_arcsec) | name_hit
        rows = out.index[idx[hit]]
        out.loc[rows, "matched"] = True
        out.loc[rows, "alert_sep_arcsec"] = sep[hit]
        out.loc[rows, "alert_magpsf"] = g["magpsf"].to_numpy(float)[j[hit]]
        out.loc[rows, "alert_ndethist"] = g["ndethist"].to_numpy(float)[j[hit]]
        out.loc[rows, "alert_nbad"] = g["nbad"].to_numpy(float)[j[hit]]
        # for name-only hits the positional nearest may be a different alert;
        # flag those rows so analyses can separate the two match paths
        name_only = rows[name_hit[hit] & (sep[hit] > radius_arcsec)]
        out.loc[name_only, "alert_name_match"] = True
    return out


def run_asteroids(root: Path, sample, out_path: Path, *, session=None,
                  edge_margin_arcsec: float = 30.0, verbose: bool = True):
    """SkyBoT-query every sample image; match objects to oneoff alerts.

    Resumable: pids already present in ``out_path`` are skipped.  Returns
    the full objects DataFrame (all returned objects inside the footprint
    margin, before magnitude/error cuts — cuts are analysis choices made
    on the stored columns).
    """
    import pandas as pd
    out_path = Path(out_path); out_path.parent.mkdir(parents=True, exist_ok=True)
    done = set()
    existing = []
    if out_path.exists() and out_path.stat().st_size > 0:
        prev = pd.read_csv(out_path)
        done = set(prev["pid"].unique()); existing.append(prev)
    frames = []
    sample = sample.copy()
    for night, gnight in sample.groupby(sample["night"].astype(str)):
        alerts = alerts_for_asteroids(root, night, set(gnight["pid"].astype(np.int64)))
        for _, row in gnight.iterrows():
            pid = int(row["pid"])
            if pid in done:
                continue
            corners_ra = [row[f"ra{i}"] for i in range(1, 5)]
            corners_dec = [row[f"dec{i}"] for i in range(1, 5)]
            cra, cdec, sr_as = quadrant_centre_radius(corners_ra, corners_dec)
            jd_mid = float(row["obsjd"]) + float(row["exptime"]) / 2.0 / 86400.0
            try:
                text = skybot_conesearch(cra, cdec, sr_as, jd_mid, session=session)
            except Exception as exc:
                if verbose: print(f"pid {pid} SkyBoT FAILED: {exc}", flush=True)
                continue
            objs = parse_skybot_text(text)
            if len(objs):
                ed = edge_distance_arcsec(objs["ra_deg"].to_numpy(),
                                          objs["dec_deg"].to_numpy(),
                                          corners_ra, corners_dec)
                objs = objs[ed >= edge_margin_arcsec].copy()
                objs["edge_dist_arcsec"] = ed[ed >= edge_margin_arcsec]
            if len(objs) == 0:
                frames.append(pd.DataFrame(columns=["pid"]))
                continue
            objs["pid"] = pid
            objs["night"] = str(row["night"])
            objs["fid"] = int(row["fid"])
            objs["jd_mid"] = jd_mid
            objs["maglimit"] = float(row["maglimit"])
            objs["shadow_class"] = row["shadow_class"]
            objs["frac_umbra_42164"] = float(row.get("frac_umbra_42164", np.nan))
            objs["frac_dfs_42164"] = float(row.get("frac_dfs_42164", np.nan))
            objs["seeing"] = float(row.get("seeing", np.nan))
            objs["band_mag"] = v_to_ztf_band(objs["vmag"].to_numpy(float), int(row["fid"]))
            objs["dmag"] = objs["band_mag"] - objs["maglimit"]
            palerts = alerts[alerts["pid"] == pid]
            objs = match_asteroids(objs, palerts)
            frames.append(objs)
            if verbose:
                print(f"pid {pid}: {len(objs)} objs in footprint, "
                      f"{int(objs['matched'].sum())} matched", flush=True)
        # flush per night so a crash loses at most one night
        if frames:
            chunk = pd.concat([f for f in frames if len(f)], ignore_index=True) \
                if any(len(f) for f in frames) else pd.DataFrame()
            frames = []
            if len(chunk):
                chunk.to_csv(out_path, mode="a", header=not out_path.exists(), index=False)
                existing.append(chunk)
    if existing:
        return pd.concat(existing, ignore_index=True)
    return pd.DataFrame()


def main(argv=None) -> int:
    import argparse
    import pandas as pd
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--root", type=Path, default=Path(__file__).resolve().parent.parent)
    ap.add_argument("--scratch", type=Path, default=Path("/tmp/pn_inject/run"))
    ap.add_argument("--target", type=int, default=400)
    ap.add_argument("--limit", type=int, default=0, help="process at most N images (pilot)")
    ap.add_argument("--outdir", type=Path, default=None)
    ap.add_argument("--detdir", type=Path, default=None,
                    help="detections CSV directory (default: <root>/data/inject, gitignored)")
    ap.add_argument("--asteroids", action="store_true",
                    help="SkyBoT known-asteroid recall run instead of injection run")
    ap.add_argument("--asteroids-out", type=Path, default=None,
                    help="objects CSV (default: <outdir>/detection_rate_asteroids.csv)")
    args = ap.parse_args(argv)
    outdir = args.outdir or (args.root / "results")
    detdir = args.detdir or (args.root / "data" / "inject")
    detdir.mkdir(parents=True, exist_ok=True)
    outdir.mkdir(parents=True, exist_ok=True)
    manifest = outdir / "detection_rate_sample.csv"
    if manifest.exists():
        sample = pd.read_csv(manifest)
    else:
        frame = build_sample_frame(args.root)
        frame.to_csv(outdir / "detection_rate_frame.csv", index=False)
        sample = stratified_sample(frame, target=args.target)
        sample.to_csv(manifest, index=False)
    if args.asteroids:
        out = run_asteroids(args.root, sample,
                            args.asteroids_out or (outdir / "detection_rate_asteroids.csv"))
        n_matched = int(out["matched"].sum()) if len(out) else 0
        print(f"asteroid objects: {len(out)} rows, {n_matched} matched", flush=True)
        return 0
    print(f"sample: {len(sample)} images; shadow classes:\n"
          f"{sample['shadow_class'].value_counts().to_string()}", flush=True)
    print(f"filters:\n{sample['fid'].value_counts().to_string()}", flush=True)
    print(f"years:\n{sample.get('year', pd.Series(dtype=int)).value_counts().sort_index().to_string()}", flush=True)
    inj_path = outdir / "detection_rate_injections.csv"
    det_path = detdir / "detection_rate_detections.csv"
    done_pids = set()
    if inj_path.exists():
        done_pids = set(pd.read_csv(inj_path, usecols=["pid"])["pid"].unique())
    rows_inj, rows_det = [], []
    todo = sample[~sample["pid"].isin(done_pids)]
    if args.limit:
        todo = todo.head(args.limit)
    for i, (_idx, row) in enumerate(todo.iterrows()):
        try:
            inj_df, det_df = process_image(row, args.root, args.scratch)
        except Exception as exc:
            print(f"[{i}] pid {row['pid']} FAILED: {exc}", flush=True)
            continue
        rows_inj.append(inj_df)
        rows_det.append(det_df)
        # rolling scratch: delete this image's downloads after processing
        import shutil
        shutil.rmtree(args.scratch / f"pid{int(row['pid'])}", ignore_errors=True)
        if (i + 1) % 10 == 0 or i == len(todo) - 1:
            if rows_inj:
                pd.concat(rows_inj, ignore_index=True).to_csv(inj_path, mode="a",
                    header=not inj_path.exists(), index=False)
                pd.concat(rows_det, ignore_index=True).to_csv(det_path, mode="a",
                    header=not det_path.exists(), index=False)
                rows_inj, rows_det = [], []
            print(f"[{i+1}/{len(todo)}] done, last pid {row['pid']}", flush=True)
    print("finished", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

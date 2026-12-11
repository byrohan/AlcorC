"""Gaia DR4 XP coefficients to flux, with the same sampling as Wonder."""
import numpy as np


def calibrate(folder):
    import gaiaxpy
    import pyarrow.parquet as pq

    wave = np.arange(640., 1041., 4.)
    spectra = {}
    for name in ("target", "templates"):
        frame = pq.read_table(folder / f"{name}.parquet").to_pandas()
        for col in frame:
            if isinstance(frame[col].iloc[0], (np.ndarray, list)):
                frame[col] = frame[col].map(lambda v: np.asarray(v, dtype=float))
        # The template cache omits correlation arrays. Only their S/N and
        # leave-one-out weights need template errors. The target has full rows.
        for band in ("bp", "rp"):
            key = f"{band}_coefficient_correlations"
            if key not in frame:
                if name == "target":
                    raise ValueError(f"Missing target {key}")
                frame[key] = frame[f"{band}_coefficients"].map(
                    lambda v: np.zeros(len(v) * (len(v) - 1) // 2))
        calibrated, grid = gaiaxpy.calibrate(
            frame, sampling=wave, save_file=False, release="dr4",
            truncation=False, disable_info=True)
        np.testing.assert_allclose(grid, wave)
        spectra[name + "_id"] = calibrated.source_id.to_numpy(dtype=np.int64)
        spectra[name + "_flux"] = np.stack(calibrated.flux)
        spectra[name + "_err"] = np.stack(calibrated.flux_error)
    return dict(wave=wave, **spectra)

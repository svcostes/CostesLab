"""
costeslab.io
============
Image I/O and metadata extraction for fluorescence microscopy files.

Supported formats: .tif/.tiff, .ics/.ids, .czi

Authors: Sylvain Costes (Costes Lab, NASA Ames / University of Pittsburgh)
"""

import numpy as np
import tifffile
from pathlib import Path


# ── Constants ──────────────────────────────────────────────────────────────
FALLBACK_DXY    = 0.19   # µm/px — typical widefield (~15µm nucleus ≈ 80px)
FALLBACK_SOURCE = (
    'FALLBACK — assumed 0.19 µm/px '
    '(~15 µm nucleus ≈ 80px). Verify with microscope settings.'
)


# ── File I/O ───────────────────────────────────────────────────────────────

def load_volume(path):
    """
    Load a microscopy image as a float32 numpy array.

    Supports: .tif/.tiff, .ics/.ids (ICS v1), .czi (Zeiss)

    Parameters
    ----------
    path : str or Path

    Returns
    -------
    np.ndarray float32
        Shape depends on file:
        - 2D grayscale : (Y, X)
        - 2D multichannel : (C, Y, X)
        - 3D : (Z, Y, X) or (C, Z, Y, X)
    """
    path = Path(path)
    ext  = path.suffix.lower()

    if ext in ('.tif', '.tiff'):
        return tifffile.imread(str(path)).astype(np.float32)

    elif ext == '.ics':
        return _load_ics(path)

    elif ext == '.czi':
        return _load_czi(path)

    else:
        raise ValueError(
            f'Unsupported format: {ext}  '
            f'(supported: .tif, .tiff, .ics/.ids, .czi)'
        )


def _load_ics(path):
    """
    Load ICS v1 image pair (.ics header + .ids binary data).
    Parses 'layout sizes' line from header to determine array shape.
    """
    ids_path = path.with_suffix('.ids')
    if not ids_path.exists():
        raise FileNotFoundError(f'IDS data file not found: {ids_path}')

    with open(path, 'r') as f:
        lines = f.readlines()

    size_line = next(
        (l for l in lines if l.startswith('layout\tsizes')), None
    )
    if size_line is None:
        raise ValueError(f'Could not find "layout sizes" in ICS header: {path}')

    sizes = list(map(int, size_line.strip().split('\t')[2:]))
    shape = tuple(sizes[1:][::-1])   # skip bits-per-element, reverse to ZYX

    with open(ids_path, 'rb') as f:
        raw = f.read()

    return np.frombuffer(raw, dtype=np.float32).reshape(shape)


def _load_czi(path):
    """Load Zeiss CZI file, squeeze singleton dimensions."""
    try:
        import czifile
    except ImportError:
        raise ImportError(
            'czifile is required to read .czi files. '
            'Install with: pip install czifile'
        )
    with czifile.CziFile(str(path)) as czi:
        return np.squeeze(czi.asarray()).astype(np.float32)


def list_images(folder, extensions=('.tif', '.tiff', '.czi', '.ics')):
    """
    List all microscopy images in a folder, sorted by name.

    Parameters
    ----------
    folder     : str or Path
    extensions : tuple of str — file extensions to include

    Returns
    -------
    list of Path
    """
    folder = Path(folder)
    files  = []
    for ext in extensions:
        files += list(folder.glob(f'*{ext}'))
        files += list(folder.glob(f'*{ext.upper()}'))
    return sorted(set(files))


# ── Metadata extraction ────────────────────────────────────────────────────

def read_tiff_metadata(path):
    """
    Extract pixel size and channel info from TIFF metadata.

    Tries in order:
    1. ImageJ metadata (most common for Fiji-saved TIFFs)
    2. OME-TIFF tags (Zeiss/Leica/Nikon exports)
    3. Bare XResolution tag (older TIFFs)
    4. Fallback: 0.19 µm/px with warning

    Parameters
    ----------
    path : str or Path

    Returns
    -------
    dict with keys:
        dxy        : float — lateral pixel size in µm
        dz         : float — axial step in µm (1.0 if unknown)
        unit       : str   — 'um' or 'assumed_um' or 'unknown'
        n_channels : int   — number of channels
        dxy_source : str   — description of how dxy was determined
    """
    result = {
        'dxy':        FALLBACK_DXY,
        'dz':         1.0,
        'unit':       'unknown',
        'n_channels': 1,
        'dxy_source': FALLBACK_SOURCE,
    }

    try:
        with tifffile.TiffFile(str(path)) as tif:
            page  = tif.pages[0]
            tags  = page.tags
            result['n_channels'] = len(tif.pages)

            # ── 1. ImageJ metadata ─────────────────────────────────────────
            if tif.is_imagej:
                ij = tif.imagej_metadata or {}
                if 'spacing' in ij:
                    result['dz'] = float(ij['spacing'])
                if 282 in tags:
                    res  = tags[282].value
                    unit = ij.get('unit', '').lower().replace('µ', 'u')
                    if isinstance(res, tuple) and len(res) == 2 and res[0] > 0:
                        dxy = res[1] / res[0]   # denominator/numerator = µm/px
                        if unit in ('micron', 'um', 'micrometer'):
                            result.update(
                                dxy=dxy, unit='um',
                                dxy_source=f'ImageJ XResolution ({dxy:.4f} µm/px)'
                            )
                        elif unit == 'nm':
                            result.update(
                                dxy=dxy / 1000, unit='um',
                                dxy_source='ImageJ XResolution, converted from nm'
                            )
                        elif 0.05 < dxy < 2.0:
                            result.update(
                                dxy=dxy, unit='assumed_um',
                                dxy_source=(
                                    f'ImageJ XResolution ({dxy:.4f}), '
                                    f'unit unclear — assumed µm'
                                )
                            )

            # ── 2. OME-TIFF ────────────────────────────────────────────────
            elif tif.is_ome:
                result = _parse_ome_metadata(tif, result)

            # ── 3. Bare XResolution tag ────────────────────────────────────
            elif 282 in tags and result['dxy_source'] == FALLBACK_SOURCE:
                res   = tags[282].value
                runit = tags[296].value if 296 in tags else 1
                if isinstance(res, tuple) and res[0] > 0:
                    dxy = res[1] / res[0]
                    if runit == 3:   dxy *= 10000   # cm → µm
                    elif runit == 2: dxy *= 25400   # inch → µm
                    if 0.05 < dxy < 2.0:
                        result.update(
                            dxy=dxy, unit='assumed_um',
                            dxy_source=(
                                f'XResolution tag only, assumed µm ({dxy:.4f})'
                            )
                        )

    except Exception as e:
        print(f'  WARNING: metadata read failed ({e}) — using fallback')

    # Sanity check
    if not (0.02 < result['dxy'] < 5.0):
        print(
            f'  WARNING: dxy={result["dxy"]:.4f} outside realistic range '
            f'[0.02, 5.0] µm — reverting to fallback'
        )
        result.update(dxy=FALLBACK_DXY, dxy_source=FALLBACK_SOURCE)

    return result


def _parse_ome_metadata(tif, result):
    """Parse OME-TIFF XML metadata for pixel size and channel count."""
    import xml.etree.ElementTree as ET

    ns   = {'o': 'http://www.openmicroscopy.org/Schemas/OME/2016-06'}
    root = ET.fromstring(tif.ome_metadata or '')
    px   = root.find('.//o:Pixels', ns)

    if px is not None:
        sx = px.get('PhysicalSizeX')
        su = px.get('PhysicalSizeXUnit', 'µm').lower().replace('µ', 'u')
        if sx:
            dxy = float(sx)
            if su == 'nm':
                dxy /= 1000
            result.update(
                dxy=dxy, unit='um',
                dxy_source=f'OME-TIFF PhysicalSizeX ({dxy:.4f} µm/px)'
            )
        sz = px.get('PhysicalSizeZ')
        if sz:
            result['dz'] = float(sz)
        nc = px.get('SizeC')
        if nc:
            result['n_channels'] = int(nc)

    return result


def assign_channels(img, dapi_channel=0, spot_channel=1):
    """
    Extract DAPI and spot channels from a multi-channel image.

    Handles shapes: (Y,X), (C,Y,X), (Z,Y,X), (C,Z,Y,X)

    Parameters
    ----------
    img          : np.ndarray
    dapi_channel : int — channel index for DAPI
    spot_channel : int — channel index for spot/foci marker

    Returns
    -------
    dapi_img, spot_img : np.ndarray
        Each is (Y,X) for 2D or (Z,Y,X) for 3D single-channel arrays.
    """
    if img.ndim == 2:
        return img.copy(), img.copy()

    elif img.ndim == 3 and img.shape[0] <= 4:
        # (C, Y, X) — small first dimension = channels
        return img[dapi_channel], img[spot_channel]

    elif img.ndim == 3:
        # (Z, Y, X) — single channel z-stack
        return img.copy(), img.copy()

    elif img.ndim == 4:
        # (C, Z, Y, X)
        return img[dapi_channel], img[spot_channel]

    else:
        raise ValueError(f'Unexpected image shape: {img.shape}')


def max_project(img):
    """
    Maximum intensity projection along Z axis.
    Returns img unchanged if already 2D.

    Parameters
    ----------
    img : np.ndarray — (Z, Y, X) or (Y, X)

    Returns
    -------
    np.ndarray (Y, X)
    """
    if img.ndim == 3:
        return img.max(axis=0)
    return img

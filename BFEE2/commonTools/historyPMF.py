"""Shared reader for one-dimensional Colvars History PMF files."""

import warnings

import numpy as np


def _historyLines(stream):
    # A restarted Colvars writer can append its dimension line without first
    # terminating the interrupted data row. Leave other inline comments intact.
    for raw in iter(stream.readline, ''):
        line = raw.strip()
        prefix, marker, suffix = line.rpartition('#')
        if marker and prefix and suffix.strip() == '1':
            yield prefix.strip(), not prefix[-1].isspace()
            yield '# 1', False
        else:
            yield line, False


def _historyRecords(stream, *, strict=True):
    """Yield data, optional Colvars grid header, and a partial-line flag."""
    rows = []
    header = None
    partial = None
    started = False
    for line, joined in _historyLines(stream):
        if not line or line.startswith('#'):
            if rows or partial is not None:
                yield np.asarray(rows).reshape(-1, 2), header, partial is not None
                rows = []
                header = None
                partial = None
                started = False
            # A blank line between a Colvars header and its data keeps the header.
            if line:
                fields = line[1:].split()
                if fields == ['1']:
                    if started or header is not None:
                        yield np.empty((0, 2)), header, True
                    started = True
                    header = None
                    continue
                # Colvars grid header: # lower_bound width point_count periodic
                if len(fields) == 4 and fields[2].isdigit() and fields[3] in ('0', '1'):
                    try:
                        new_header = (float(fields[0]), float(fields[1]), int(fields[2]), int(fields[3]))
                    except ValueError:
                        continue  # An unrelated comment, not a numeric grid header.
                    if header is not None:
                        # A restart may append a new grid after a header-only frame.
                        yield np.empty((0, 2)), header, True
                    header = new_header
            continue

        if partial is not None:
            raise ValueError(f'Invalid History PMF row: {partial}')
        if strict and joined:
            # Even a valid float prefix may have lost its exponent during restart.
            partial = line
            continue
        fields = line.split()
        try:
            rows.append((float(fields[0]), float(fields[1])))
        except (IndexError, ValueError):
            if not strict or line.lower().startswith('lambda='):
                continue  # Raw readers historically ignored non-data lines.
            # A restart may append a separator and new frames after a short write.
            # Only accept a partial number at a frame boundary, never mid-grid.
            if len(fields) <= 2 and all(c in '+-.0123456789Ee' for c in ''.join(fields)):
                partial = line
                continue
            raise ValueError(f'Invalid History PMF row: {line}') from None

    if rows or started or header is not None or partial is not None:
        yield np.asarray(rows).reshape(-1, 2), header, partial is not None or not rows


def iterHistoryFrames(stream):
    """Yield each nonempty (N, 2) frame and its optional declared grid size."""
    for frame, header, _ in _historyRecords(stream, strict=False):
        if len(frame):
            yield frame, header[2] if header is not None else None


def readCompleteHistory(path, *, on_warning=None, keep_slots=False):
    """Validate one grid. Keep missing time slots as None when pairing histories."""
    with open(path, encoding='utf-8') as stream:
        records = list(_historyRecords(stream))
    headers = [h for _, h, _ in records if h is not None]
    if headers and not np.allclose(headers, headers[0], rtol=0, atol=1e-8):
        raise ValueError(f'Inconsistent History PMF grids in {path}')
    longest = max((f for f, _, partial in records if not partial), key=len, default=None)
    if longest is None or len(longest) < 2:
        raise ValueError(f'No complete History PMF frame found in {path}')
    grid = longest[:, 0]
    size = headers[0][2] if headers else len(grid)
    if len(grid) > size:
        raise ValueError(f'Unexpected History PMF frame size in {path}')
    steps = np.diff(grid)
    width = headers[0][1] if headers else steps[0]
    if np.any(steps <= 0) or not np.allclose(steps, width, rtol=1e-5, atol=1e-8):
        raise ValueError(f'Invalid History PMF grid in {path}')
    frames = []
    skipped = 0
    for frame, _, partial in records:
        if not np.isfinite(frame).all():
            raise ValueError(f'Invalid History PMF frame in {path}')
        if len(frame) > len(grid) or not np.allclose(frame[:, 0], grid[:len(frame)], rtol=0, atol=1e-8):
            raise ValueError(f'Inconsistent History PMF grids in {path}')
        if not partial and len(frame) == size:
            frames.append(frame)
        else:
            skipped += 1
            if keep_slots:
                frames.append(None)
    if skipped == len(records):
        raise ValueError(f'No complete History PMF frame found in {path}')
    if skipped:
        warn = warnings.warn if on_warning is None else on_warning
        warn(f'Skipped {skipped} incomplete History PMF frame(s) in {path}. '
             'Using only complete frames.')
    return frames

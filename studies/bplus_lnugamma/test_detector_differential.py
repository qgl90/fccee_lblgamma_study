import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from detector_differential import COS_EDGES, E_EDGES, migration, rest_frame


def test_rest_frame_preserves_mass_and_aligns_boost():
    b = np.array([[5.0, 0.0, 0.0, 3.0]])
    p = np.array([[2.0, 1.0, 0.0, 1.0]])
    rest = rest_frame(p, b)
    assert np.isclose(rest[0, 0], 1.75)
    assert np.isclose(rest[0, 1], 1.0)
    assert np.isclose(rest[0, 3], -0.25)
    assert np.isclose(rest[0, 0] ** 2 - np.sum(rest[0, 1:] ** 2), 2.0)


def test_migration_normalises_rows_and_reports_diagonal_purity():
    truth = np.array([1.1, 1.1, 1.3, 1.3])
    reco = np.array([1.1, 1.3, 1.3, 1.3])
    result = migration(truth, reco, E_EDGES, np.ones(4))
    matrix = np.asarray(result['matrix'])
    assert np.allclose(matrix.sum(axis=1), np.asarray(result['truth']))
    assert np.allclose(matrix.sum(axis=1), np.asarray(result['truth']))
    normalized = np.asarray(result['normalized'])
    nonzero = normalized.sum(axis=1) > 0
    assert np.allclose(normalized[nonzero].sum(axis=1), 1.0)
    assert np.isclose(result['purity'][0], 1.0)
    assert np.isclose(result['purity'][1], 2.0 / 3.0)
    assert np.isclose(result['off_diagonal_fraction'], 1.0 / 4.0)


def test_angle_bins_cover_unit_interval():
    assert COS_EDGES[0] == -1.0
    assert COS_EDGES[-1] == 1.0
    assert np.all(np.diff(COS_EDGES) > 0)

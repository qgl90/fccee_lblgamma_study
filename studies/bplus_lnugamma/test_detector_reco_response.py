#!/usr/bin/env python3
"""Checks that the reconstructed response closure is the identity at zero response."""

import csv
import sys
import unittest
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / 'calo_designs'))

from central_loose import INVARIANT_MASS_POLICY  # noqa: E402
from central_loose_report import count, inputs  # noqa: E402
from charged_bdt_pilot import get_table  # noqa: E402
from detector_reco_response import (  # noqa: E402
    ZERO, candidate_photon, recompute, smear)

SIGNAL = REPO / 'outputs/studies/bplus_lnugamma/corrected_mass500_v4/independent/bplus2enugamma_phsp'


class ReconstructedResponse(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        _, _, rows = get_table(SIGNAL, policy=INVARIANT_MASS_POLICY)
        cls.row = next(r for r in rows if float(r['pass_same_hemi']) and float(r['pass_b_proxy'])
                            and r.get('e_gamma_star_min') not in (None, ''))
        with inputs(SIGNAL) as get:
            cls.event = next(r for r in csv.DictReader(get('events.csv').splitlines())
                             if count(r['event_entry']) == count(cls.row['event_entry']))

    def test_zero_response_is_identity(self):
        photon = candidate_photon(self.row)
        result = smear(photon, ZERO, np.zeros(4))
        self.assertTrue(np.allclose(result, photon))

    def test_recompute_recovers_nominal_candidate(self):
        photon = candidate_photon(self.row)
        result = recompute(self.row, self.event, photon)
        self.assertAlmostEqual(result['m_vis'], float(self.row['m_vis']), places=4)
        self.assertAlmostEqual(result['m_corr'], float(self.row['m_corr']), places=4)
        self.assertAlmostEqual(result['eg_min'], float(self.row['e_gamma_star_min']), places=4,
                               msg='identity e_gamma_star_min must close')
        self.assertEqual(result['pass_all'], bool(float(self.row['pass_all'])))


if __name__ == '__main__':
    unittest.main()

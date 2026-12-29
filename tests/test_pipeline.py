from io import StringIO
import unittest

import numpy as np

from isoclassify.direct.classify import obsdata
from isoclassify.pipeline import PipelineDirect


class TestPipelineInputs(unittest.TestCase):
    def read_star(self, values):
        # A placeholder in a different row makes pandas infer text columns.
        csv = StringIO(
            'id_starname,band,dust,grid,vmag,vmag_err,ra,dec\n'
            'target,vmag,none,mesa,' + values + '\n'
            'other,vmag,none,mesa,unknown,unknown,unknown,unknown\n'
        )
        return PipelineDirect(csv=csv, id_starname='target', outdir='.', plot='none')

    def test_mixed_columns(self):
        pipeline = self.read_star('5.5,0.039,12.5,-8.0')
        star = obsdata()
        pipeline.addmag(star)
        np.testing.assert_allclose(star.mag + np.array([-1., 1.]) * star.mage,
                                   [5.461, 5.539])
        self.assertEqual(pipeline.const['ra'], 12.5)
        self.assertEqual(pipeline.const['dec'], -8.0)
        self.assertEqual(pipeline.const['band'], 'vmag')

    def test_missing_magnitude(self):
        pipeline = self.read_star(',,12.5,-8.0')
        pipeline.print_constraints()
        self.assertEqual(pipeline.const['vmag'], -99)
        self.assertEqual(pipeline.const['vmag_err'], -99)

    def test_invalid_uncertainty(self):
        with self.assertRaises(ValueError):
            self.read_star('5.5,unknown,12.5,-8.0')

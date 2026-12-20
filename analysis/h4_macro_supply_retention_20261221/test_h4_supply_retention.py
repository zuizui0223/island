import unittest
import numpy as np
from h4_supply_retention import split, validate

class SupplyRetention(unittest.TestCase):
    def test_pure_source_change(self):
        w=np.array([[.75,.25],[.25,.75]])
        retained=w*np.array([.2,.8])
        np.testing.assert_allclose(split(w,retained),[-.3,-.3,0.],atol=1e-12)

    def test_pure_retention_change(self):
        w=np.array([[.5,.5],[.5,.5]])
        retained=np.array([[.1,.3],[.2,.4]])
        np.testing.assert_allclose(split(w,retained),[-.2,0.,-.2],atol=1e-12)

    def test_no_overlap_not_imputed(self):
        with self.assertRaises(ValueError):
            split(np.array([[1.,0.],[.25,.75]]),np.array([[.5,0.],[.1,.2]]))

    def test_impossible_shared(self):
        with self.assertRaises(ValueError):
            validate(np.array([[1.]]),np.array([[1.]]),np.array([[2.]]))

if __name__=='__main__': unittest.main()

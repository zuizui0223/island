import unittest
import numpy as np
from h4_adjusted_retention import estimate
class TestOverlap(unittest.TestCase):
    def test_balance_and_decomposition(self):
        x=np.column_stack([np.ones(40),np.r_[np.linspace(-2,1,20),np.linspace(-1,2,20)]])
        t=np.repeat([0,1],20)
        a=np.tile([.4,.6],(40,1))
        c=a*np.where(t[:,None]==1,.4,.6)
        ret=estimate(x,t,np.ones(40),a,c,np.arange(40))
        self.assertIsNotNone(ret)
        e,ess,bess,balance,*_=ret
        np.testing.assert_allclose(e,[.2,0,.2],atol=1e-7)
        self.assertLess(balance,1e-7)
    def test_separation(self):
        t=np.repeat([0,1],20)
        x=np.column_stack([np.ones(40),t])
        a=np.tile([.4,.6],(40,1))
        self.assertIsNone(estimate(x,t,np.ones(40),a,a,np.arange(40)))
if __name__=='__main__': unittest.main()

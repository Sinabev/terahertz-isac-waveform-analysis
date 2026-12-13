import unittest
import numpy as np
from scipy.special import erfc
from communication_link import link_snr, trial
class LinkTests(unittest.TestCase):
    def test_budget(self):
        for d in (5,15,25):
            self.assertAlmostEqual(link_snr(10,d,0)/link_snr(0,d,0),10)
            self.assertGreater(link_snr(0,d,0),link_snr(0,d,.001))
        self.assertGreater(link_snr(0,5,0),link_snr(0,15,0))
    def test_awgn(self):
        rng=np.random.default_rng(42)
        for snr in (.5,1,2,4):
            ref=.5*erfc(np.sqrt(snr))
            for spread in (False,True):
                k,n=trial(snr,spread,rng,32)
                self.assertLess(abs(k/n-ref),6*np.sqrt(ref*(1-ref)/n)+5/n)
if __name__=='__main__':unittest.main()

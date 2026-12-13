import unittest
import numpy as np
from waveform_study import *

class WaveformTests(unittest.TestCase):
    def test_zc(self):
        for length,roots in ((127,(1,3,7)),(2048,(1,3,5,7))):
            for root in roots:
                seq=zadoff_chu(root,length)
                np.testing.assert_allclose(abs(seq),1,atol=1e-12)
                ac=np.fft.ifft(abs(np.fft.fft(seq))**2)/length
                self.assertLess(np.max(abs(ac[1:])),1e-8)
        with self.assertRaises(ValueError): zadoff_chu(2,2048)

    def test_power_and_oversampling(self):
        rng=np.random.default_rng(2026);radar=zadoff_chu(3,NRADAR)
        for _ in range(20):
            symbols=2*rng.integers(0,2,NCOMM)-1
            for spread in (False,True):
                a=time_signal(symbols,radar,spread,1);b=time_signal(symbols,radar,spread,4)
                np.testing.assert_allclose(a,b[::4],atol=1e-11)
                self.assertAlmostEqual(np.mean(abs(b)**2),1)
                self.assertGreaterEqual(papr(b)+1e-9,papr(a))

    def test_range_doppler_grid(self):
        rng=np.random.default_rng(2026)
        for snr in (-15,-5,10):
            for distance in (.2,2.4,6.8,7.5):
                for velocity in (-35,0,45):
                    with self.subTest(snr=snr,distance=distance,velocity=velocity):
                        obs,p=radar_observation(distance,velocity,snr,rng,nsymbols=64)
                        r,v,*_=estimate_target(obs,p)
                        self.assertLess(abs(r-distance),C/(2*NRADAR*DELTA_F))
                        self.assertLess(abs(v-velocity),WAVELENGTH/(2*64*SYMBOL_TIME))
    def test_invalid_delay(self):
        for distance in (-1,10):
            with self.assertRaises(ValueError): radar_observation(distance,0,0,np.random.default_rng(1))

if __name__=='__main__': unittest.main()

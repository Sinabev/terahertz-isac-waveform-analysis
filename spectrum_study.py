"""Power spectral density of the communication and sensing subbands."""
import argparse
from pathlib import Path
import numpy as np
from scipy.signal import welch
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from waveform_study import BW,NFFT,NCOMM,NRADAR,CP,zadoff_chu


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,default=Path('examples'));a=p.parse_args();a.output.mkdir(parents=True,exist_ok=True)
    rng=np.random.default_rng(42);n=64;comm=2*rng.integers(0,2,(n,NCOMM))-1;radar=np.tile(zadoff_chu(3,NRADAR),(n,1));rows=[]
    fig,axes=plt.subplots(1,2,figsize=(11,4),layout='constrained')
    for ax,spread in zip(axes,(False,True)):
        c=np.fft.fft(comm,axis=1,norm='ortho') if spread else comm
        components=[np.c_[c,np.zeros_like(radar)],np.c_[np.zeros_like(c),radar],np.c_[c,radar]]
        for x,label in zip(components,('Communication','Radar','Joint waveform')):
            time=np.fft.ifft(x,axis=1,norm='ortho');assert np.allclose(np.sum(abs(x)**2),np.sum(abs(time)**2));wave=np.c_[time[:,-CP:],time].ravel()
            f,psd=welch(wave,fs=BW,nperseg=NFFT,return_onesided=False,detrend=False);f=np.fft.fftshift(f);psd=np.fft.fftshift(psd);integrated=psd.sum()*BW/NFFT;assert abs(integrated-np.mean(abs(wave)**2))<.035
            rows.append((int(spread),label,integrated));ax.plot(f/1e9,10*np.log10(np.maximum(psd*BW,1e-12)),label=label,alpha=.85)
        ax.set(title='DFT-spread' if spread else 'OFDM',xlabel='Baseband frequency (GHz)',ylabel='Normalized PSD (dB)');ax.grid(alpha=.3);ax.legend(fontsize=8);ax.set_ylim(-55,15)
    fig.savefig(a.output/'subband_psd.png',dpi=150);plt.close(fig)
    import csv
    with (a.output/'psd_power.csv').open('w',newline='') as f:w=csv.writer(f);w.writerow(['spread','component','integrated_power']);w.writerows(rows)
    print('Six PSD/Parseval checks passed')
if __name__=='__main__':main()

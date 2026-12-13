"""BPSK communication on the joint OFDM/DFT-spread allocation."""
import argparse,csv
from pathlib import Path
import numpy as np
from scipy.special import erfc
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from waveform_study import C,FC,BW,NFFT,NCOMM,NRADAR,CP,zadoff_chu


def link_snr(tx_dbm,distance,angle,absorption_db_km=10,temperature=290):
    # Illustrative free-space link budget with Gaussian pointing loss.
    wavelength=C/FC; radius=.05*np.sqrt(1+(wavelength*distance/(np.pi*.05**2))**2)
    pointing=np.exp(-2*(distance*np.tan(angle)/radius)**2)
    received=10**((tx_dbm-30)/10)*.5*10**4*(wavelength/(4*np.pi*distance))**2*10**(-absorption_db_km*distance/1000/10)*pointing
    noise=1.380649e-23*temperature*BW/2
    return received/noise


def trial(snr,spread,rng,frames=64):
    bits=rng.integers(0,2,(frames,NCOMM)); symbols=2*bits-1
    pilots=np.tile(zadoff_chu(3,NRADAR),(frames,1))
    freq=np.concatenate((np.fft.fft(symbols,axis=1,norm='ortho') if spread else symbols,pilots),axis=1)
    time=np.fft.ifft(freq,axis=1,norm='ortho'); wave=np.concatenate((time[:,-CP:],time),axis=1)
    noise=(rng.normal(size=wave.shape)+1j*rng.normal(size=wave.shape))/np.sqrt(2*snr)
    rx=np.fft.fft((wave+noise)[:,CP:],axis=1,norm='ortho')[:,:NCOMM]
    if spread:rx=np.fft.ifft(rx,axis=1,norm='ortho')
    return int(np.count_nonzero((rx.real>0)!=bits)),bits.size


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,default=Path('examples'));p.add_argument('--frames',type=int,default=64);a=p.parse_args();a.output.mkdir(exist_ok=True,parents=True)
    rng=np.random.default_rng(2026);rows=[]
    for snr_db in (-4,-2,0,2,4,6,8):
        snr=10**(snr_db/10);ref=.5*erfc(np.sqrt(snr))
        for spread in (False,True):
            errors,n=trial(snr,spread,rng,a.frames);ber=errors/n
            assert abs(ber-ref)<6*np.sqrt(ref*(1-ref)/n)+5/n
            rows.append([snr_db,'DFT-spread' if spread else 'OFDM',errors,n,ber,ref])
    with (a.output/'ber.csv').open('w',newline='') as f:w=csv.writer(f);w.writerow(['Eb/N0 dB','waveform','errors','bits','BER','theory']);w.writerows(rows)
    fig,ax=plt.subplots(figsize=(7,4.5),layout='constrained')
    for mode in ('OFDM','DFT-spread'):
        r=np.array([[v[0],v[4]] for v in rows if v[1]==mode]);ax.semilogy(r[:,0],np.where(r[:,1]>0,r[:,1],np.nan),'o-',label=mode)
    grid=np.linspace(-4,8,100);ax.semilogy(grid,.5*erfc(np.sqrt(10**(grid/10))),'k--',label='BPSK theory');ax.set(xlabel='Eb/N0 (dB)',ylabel='BER',title='Coherent BPSK with radar subcarriers');ax.grid(True,which='both',alpha=.3);ax.legend();fig.savefig(a.output/'ber.png',dpi=150);plt.close(fig)
    fig,ax=plt.subplots(figsize=(7,4.5),layout='constrained');powers=np.arange(-10,41,5);budget=[]
    for d in (5,15,25):
        for ang in (0,.001,.003):
            snr=np.array([link_snr(p,d,ang) for p in powers]);ax.plot(powers,10*np.log10(np.maximum(snr,1e-300)),label=f'{d} m, {ang*1000:g} mrad');budget.extend((d,ang,p,s) for p,s in zip(powers,snr))
    ax.set(xlabel='Transmit power (dBm)',ylabel='Communication SNR (dB)',title='Illustrative free-space link budget');ax.grid(alpha=.3);ax.legend(ncol=2,fontsize=8);fig.savefig(a.output/'link_budget.png',dpi=150);plt.close(fig)
    np.savetxt(a.output/'link_budget.csv',budget,delimiter=',',header='distance_m,angle_rad,tx_dbm,snr_linear',comments='')
    print(f'{len(rows)} BER points passed; {sum(r[3] for r in rows)} bit decisions')

if __name__=='__main__':main()

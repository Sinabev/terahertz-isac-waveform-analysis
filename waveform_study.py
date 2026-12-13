import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

C = 299792458.0
FC = .85e12
BW = 20e9
NFFT = 4096
NCOMM = NFFT//2
NRADAR = NFFT-NCOMM
CP = NFFT//4
DELTA_F = BW/NFFT
SYMBOL_TIME = (NFFT+CP)/BW
WAVELENGTH = C/FC


def zadoff_chu(root, length):
    if np.gcd(root, length) != 1:
        raise ValueError('Root and length must be coprime')
    n = np.arange(length, dtype=float)
    return np.exp(-1j*np.pi*root*n*(n+(length % 2))/length)


def time_signal(symbols, radar, spread=False, oversample=4):
    n = len(symbols)+len(radar)
    if spread:
        symbols = np.fft.fft(symbols, norm='ortho')
    frequency = np.r_[symbols, radar]
    # Insert zeros outside the occupied band for oversampled PAPR measurement.
    shifted = np.fft.fftshift(frequency)
    extra = n*(oversample-1)
    padded = np.pad(shifted, (extra//2, extra-extra//2))
    return np.fft.ifft(np.fft.ifftshift(padded), norm='ortho')*np.sqrt(oversample)


def papr(x):
    power = abs(x)**2
    return 10*np.log10(power.max()/power.mean())


def radar_observation(distance, velocity, snr_db, rng, nsymbols=128):
    tau = 2*distance/C
    if not 0 <= tau < CP/BW:
        raise ValueError('This model requires the target delay to fit within the CP')
    frequency = np.fft.fftfreq(NFFT, d=1/BW)[NCOMM:]
    slow_time = np.arange(nsymbols)*SYMBOL_TIME
    fd = 2*velocity/WAVELENGTH
    pilot = zadoff_chu(3, NRADAR)
    # Stop-and-hop frequency-domain echo, with unit target amplitude.
    echo = pilot[:,None]*np.exp(-2j*np.pi*frequency[:,None]*tau)*np.exp(2j*np.pi*fd*slow_time)
    noise = (rng.normal(size=echo.shape)+1j*rng.normal(size=echo.shape))/np.sqrt(2*10**(snr_db/10))
    return echo+noise, pilot


def estimate_target(observation, pilot):
    nsymbols = observation.shape[1]
    # Known transmitted pilots are removed; the true target parameters are not used.
    channel = observation*np.conj(pilot[:,None])
    range_bins = 2*NRADAR
    doppler_bins = 4*nsymbols
    rd = np.fft.fftshift(np.fft.fft(np.fft.ifft(channel, n=range_bins, axis=0), n=doppler_bins, axis=1),axes=1)
    distances = C*np.arange(range_bins)/(2*range_bins*DELTA_F)
    velocities = np.fft.fftshift(np.fft.fftfreq(doppler_bins,SYMBOL_TIME))*WAVELENGTH/2
    # Restrict the search to the model's valid CP interval, not a known target range.
    valid = distances<C*CP/(2*BW)
    index = np.unravel_index(np.argmax(abs(rd[valid,:])),rd[valid,:].shape)
    return distances[valid][index[0]],velocities[index[1]],abs(rd[valid,:]),distances[valid],velocities


def main():
    p=argparse.ArgumentParser();p.add_argument('--frames',type=int,default=1000);p.add_argument('--output',type=Path,default=Path('examples'));args=p.parse_args()
    if args.frames<100: p.error('At least 100 frames are required for CCDF')
    args.output.mkdir(parents=True,exist_ok=True)
    rng=np.random.default_rng(42)
    for length in (127,NRADAR):
        seq=zadoff_chu(3,length)
        ac=np.fft.ifft(abs(np.fft.fft(seq))**2)/length
        assert np.max(abs(ac[1:]))<1e-8
    radar=zadoff_chu(3,NRADAR)
    results=[]
    for _ in range(args.frames):
        b=2*rng.integers(0,2,NCOMM)-1
        a=time_signal(b,radar);d=time_signal(b,radar,True)
        assert np.isclose(np.mean(abs(a)**2),np.mean(abs(d)**2))
        results.append([papr(a),papr(d)])
    assert np.isclose(papr(a),papr(.001*a))
    values=np.array(results)
    fig,ax=plt.subplots(figsize=(7,5),layout='constrained')
    for v,label in zip(values.T,('OFDM','DFT-spread communication carriers')):
        ax.semilogy(np.sort(v),np.arange(len(v),0,-1)/len(v),label=label)
    ax.set(title='PAPR complementary cumulative distribution',xlabel='PAPR (dB)',ylabel='Empirical exceedance probability');ax.grid(True,which='both',alpha=.3);ax.legend();fig.savefig(args.output/'papr_ccdf.png',dpi=150);plt.close(fig)
    np.savetxt(args.output/'papr.csv',values,delimiter=',',header='OFDM dB,DFT-spread dB',comments='')
    rows=[]
    for distance in (1,3,5,7):
        for velocity in (-5,5,15):
            obs,pilot=radar_observation(distance,velocity,-5,rng)
            rhat,vhat,rd,ranges,speeds=estimate_target(obs,pilot)
            rows.append([distance,velocity,rhat,vhat])
            assert abs(rhat-distance)<C/(2*NRADAR*DELTA_F)
            assert abs(vhat-velocity)<WAVELENGTH/(2*128*SYMBOL_TIME)
            if distance==5 and velocity==15:
                fig,ax=plt.subplots(figsize=(8,5),layout='constrained')
                db=20*np.log10(np.maximum(rd/rd.max(),1e-6));j=np.abs(speeds)<40
                im=ax.pcolormesh(speeds[j],ranges,db[:,j],shading='auto',cmap='viridis',vmin=-45,vmax=0)
                ax.set(xlabel='Radial velocity (m/s)',ylabel='Range (m)',title='Range–Doppler map, -5 dB per pilot');fig.colorbar(im,ax=ax,label='Relative magnitude (dB)');fig.savefig(args.output/'range_doppler.png',dpi=150);plt.close(fig)
    with (args.output/'targets.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['true range m','true velocity m/s','estimated range m','estimated velocity m/s']);w.writerows(rows)
    print('90th percentile PAPR:',np.quantile(values,.9,axis=0))
    print(f'{len(rows)} blind target estimates and sequence/power checks passed')


if __name__=='__main__': main()

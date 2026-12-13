# Terahertz Integrated Sensing and Communications (ISAC)

**OFDM · DFT-spread OFDM (SC-FDMA principle) · BPSK · PSD · PAPR · Range–Doppler**

This study investigates **joint data transmission and radar sensing at terahertz frequencies**, comparing waveform power, spectral allocation, communication reliability and range–Doppler estimation. It separates communication and sensing subcarriers, compares the peak power of conventional and DFT-spread OFDM allocations, and estimates range and radial velocity from simulated radar echoes. The 1,000-waveform experiment shows a roughly 0.77 dB reduction in the 90th-percentile PAPR; twelve range–Doppler examples and a 36-case independent grid check the sensing path.

![Range–Doppler estimate](examples/range_doppler.png)

*Simulated single target at 5 m and 15 m/s, with −5 dB SNR per received pilot. The location of the peak is estimated from noisy observations rather than supplied target coordinates.*

| Waveform PAPR (90th percentile) | Range estimate | Velocity estimate |
| :---: | :---: | :---: |
| **9.777 → 9.009 dB** | **4.9990 m** | **14.7998 m/s** |

[1,000 PAPR realizations](examples/papr.csv) · [12 sensing cases](examples/targets.csv) · [PAPR distribution](examples/papr_ccdf.png)

*Based on research conducted during my summer internship at Sabancı University in 2025.*

## Motivation

ISAC aims to share spectral and waveform resources between communication and sensing functions. At high carrier frequencies, the same platform may need to transfer data while also estimating the location or movement of nearby objects. Transmit power constraints, waveform peaks and the resolution of sensing algorithms become closely related engineering concerns.

Three independent numerical experiments isolate spectrum and power allocation, communications BER and link budget, and radar estimation. The plots and CSV outputs support direct comparisons under controlled assumptions.

## Waveform configuration

| Parameter | Value |
|---|---:|
| Carrier frequency | 0.85 THz |
| Total bandwidth | 20 GHz |
| FFT size | 4096 |
| Communication subcarriers | 2048 |
| Radar subcarriers | 2048 |
| Cyclic prefix | 1024 samples |
| Subcarrier spacing | 4.8828125 MHz |
| Radar pilot | Zadoff–Chu sequence, root 3 |
| Communication alphabet | BPSK |

```mermaid
flowchart LR
    A[Communication BPSK symbols] --> B[Direct mapping or DFT spreading]
    C[Zadoff-Chu radar pilots] --> D[Shared OFDM allocation]
    B --> D
    D --> E[Oversampled IFFT]
    E --> F[PAPR CCDF]
    C --> G[Target delay and Doppler model]
    G --> H[Remove known pilots]
    H --> I[Range IFFT and Doppler FFT]
    I --> J[Peak estimation]
```

### PAPR analysis

In conventional OFDM, independent data symbols are placed directly on communication subcarriers. The comparison waveform applies a unitary DFT to the communication symbols before mapping them, while keeping the radar pilot block unchanged. Both frequency-domain allocations are transformed to time-domain signals using a four-times oversampled IFFT so the sampled peaks are better represented. Average power is checked for equality.

Peak-to-average power ratio is `10 log10(max |s|² / mean |s|²)`. The empirical complementary cumulative distribution shows the probability of exceeding a given PAPR. Over 1,000 random waveform realizations, the measured 90th percentiles were **9.777 dB** for the OFDM allocation and **9.009 dB** for DFT-spread communication carriers, a reduction of approximately 0.77 dB in this configuration.

![Empirical PAPR CCDF](examples/papr_ccdf.png)

### Radar processing

A monostatic single-target echo introduces round-trip delay `τ = 2R/c` and Doppler `fD = 2v/λ`. The modeled radar pilot observations contain a phase progression across subcarriers due to delay and across consecutive symbols due to Doppler. Independent complex noise is added. The receiver removes the known pilot, takes an inverse FFT along frequency and an FFT along slow time, and searches the magnitude of the resulting range–Doppler map for the strongest valid peak.

The search is restricted to delays that fit inside the cyclic prefix. For this configuration the corresponding range interval extends to about 7.67 m. Zero padding refines the plotted bin grid but does not increase fundamental sensing resolution, which is determined by occupied sensing bandwidth and coherent observation duration. The estimator is not given the true target range or velocity.

## Spectrum and power allocation

![Communication and sensing subband spectra](examples/subband_psd.png)

`spectrum_study.py` forms the communication-only, radar-only and joint frequency allocations, transforms each into time-domain symbols and appends the cyclic prefix. Welch PSD estimates show both subbands and their combined spectral occupancy. Parseval's identity is checked before CP insertion, and integrated PSD is compared with mean time-domain power.

| Allocation | Integrated communication power | Integrated sensing power | Joint power |
|---|---:|---:|---:|
| OFDM | 0.49976 | 0.49985 | 0.99957 |
| DFT-spread | 0.50003 | 0.49985 | 0.99997 |

The unit-power normalization isolates waveform shape from transmit-power differences. Spreading modifies the communication waveform while preserving its allocated average energy and the radar pilot block.

## Communications performance

![BPSK BER with joint sensing allocation](examples/ber.png)

`communication_link.py` generates BPSK symbols, maps them onto the communication subcarriers, inserts the radar sequence in the remaining subcarriers, performs the IFFT and adds the CP. The channel adds circular complex AWGN. The receiver removes the CP, applies the FFT, extracts communication carriers and reverses the unitary DFT spreading when enabled. Each BER point uses 131,072 bits; 14 points cover two waveforms and seven Eb/N0 values. All pass a binomial-error-based comparison with coherent BPSK theory.

| Eb/N0 | OFDM BER | DFT-spread BER | Theory |
|---:|---:|---:|---:|
| 0 dB | 0.08018 | 0.07948 | 0.07865 |
| 4 dB | 0.01247 | 0.01337 | 0.01250 |
| 8 dB | 0.000168 | 0.000198 | 0.000191 |

DFT spreading does not provide an intrinsic AWGN BER gain when both waveforms have equal energy, coherent detection and a unitary transform. Its benefit here is the PAPR behavior.

### Link-budget sensitivity

![Illustrative THz communication link budget](examples/link_budget.png)

A separate analytical calculation examines transmit power, distance (5, 15, 25 m) and pointing angle (0, 1, 3 mrad). It uses Friis free-space power loss, 20 dB gain at each antenna, 50% communication power allocation, a Gaussian pointing-loss model, 10 dB/km assumed atmospheric attenuation and 290 K thermal noise over the 10 GHz communication band. The attenuation coefficient is an illustrative parameter, not a measured atmospheric absorption spectrum. These analytical communication distances are distinct from the radar experiment's CP-limited range. The link budget does not feed the AWGN BER or sensing sweeps.

## Validation and measured outputs

The script verifies the cyclic autocorrelation of odd- and even-length Zadoff–Chu sequences, invariance of PAPR to scaling, equal average waveform power and twelve target-estimation cases (four ranges between 1 and 7 m and three velocities). All twelve estimates were within the specified range and Doppler resolution tolerances at −5 dB pilot SNR.

| Example target | Estimated value |
|---|---:|
| Range 5 m | 4.9990 m |
| Radial velocity 15 m/s | 14.7998 m/s |

The [target table](examples/targets.csv) and [PAPR samples](examples/papr.csv) contain every measured result.

### Extended numerical checks

| Test | Coverage |
|---|---|
| Zadoff–Chu sequence | Seven valid root/length combinations, plus a non-coprime root rejection |
| Waveform consistency | 40 conventional/DFT-spread comparisons; exact original samples recovered from the 4× grid |
| Range–Doppler | 36 independent combinations of 4 ranges (0.2–7.5 m), 3 velocities (−35, 0, 45 m/s), and 3 pilot SNRs (−15, −5, 10 dB) |
| Model boundary | Negative and out-of-prefix delays rejected |

All of these numerical checks pass using the stated single-target model. Range and Doppler errors are bounded by one nominal resolution cell in the tests. The 36-case grid uses 64 coherent symbols, while the illustrated experiment uses 128.

## Files and execution

| File | Purpose |
|---|---|
| `waveform_study.py` | Zadoff–Chu pilots, waveform generation, oversampled PAPR, echo model, range–Doppler estimator and verification |
| `spectrum_study.py` | Subband PSD, energy conservation and numerical integration |
| `communication_link.py` | BPSK BER and analytical link budget |
| `test_link.py` | Independent BER and link-budget checks |
| `test_waveform.py` | Independent sequence, oversampling, delay-bound and range–Doppler tests |
| `requirements.txt` | NumPy, SciPy and Matplotlib |
| `examples/` | PAPR CCDF, range–Doppler figure and measured CSV outputs |

```bash
python -m pip install -r requirements.txt
python -m unittest -v test_waveform test_link
python waveform_study.py --frames 1000 --output results
python communication_link.py --output results
python spectrum_study.py --output results
```

The radar model assumes a single unit-amplitude target, ideal pilot knowledge, a stop-and-hop frequency-domain echo and a delay shorter than the cyclic prefix. The BER experiment assumes AWGN and coherent synchronization; the separate link-budget calculation uses a simplified analytical propagation model. Nonlinear power amplifiers, multipath clutter, atmospheric spectroscopy and measured THz hardware performance are outside these controlled experiments.

Continuous integration executes the numerical verification scripts. All plotted data are available in `examples/`.

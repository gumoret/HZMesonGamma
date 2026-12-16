# Hrare integration - HPhi 2024 ggH

Validation milestone: 16 December 2026.
Status: preliminary end-to-end validation completed.

## Repository references

Hrare - branch torino-integration:
- b81e18c: Torino workflow adaptation
- e1d51ae: HPhi production, Slurm and validation

HZMesonGamma - branch hrare-integration:
- bfddb40: Hrare input compatibility
- 720c967: double precision histograms
- ac6d399: lazy loading of photon scale factors

## Data production

- Year: 2024
- Category: ggH
- Channel: H -> Phi Gamma
- Primary datasets: EGamma0 and EGamma1, eras C-I
- Golden JSON filtering
- NanoAOD files per region: 75469
- Successful production jobs: 768
- Main production walltime: 7h 11min
- Effective parallel speedup: 38.9
- Duplicate events within each region: 0

## Preselection

                         MC          CR          SR
Hrare entries            326954      392084      179378
After preselection       295186       38875       18966

MC weighted yield (BR=1): 424354.3856
Integrated luminosity: 109.82 fb-1
Scale factors: disabled in Hrare production

## BDT

Input variables:
- cosTheta
- mesonPt/bosonMass
- mesonEta
- photonEt/bosonMass

ROC integral: 0.781

Category thresholds:
- cat0: BDT >= 0.48419289281511313
- cat1: -0.1475652826924324 <= BDT < 0.48419289281511313

Weighted signal efficiency:
- cat0: 39.94%
- cat1: 38.05%
- combined: 77.99%

## Signal normalization (BR=1)

- cat0: 169479.24980673168
- cat1: 161458.91971646456

## Signal fits

                       cat0       cat1
Mean [GeV]             124.803    124.822
Sigma [GeV]              0.900      0.940
Chi2/ndof                1.162      2.142

## Expected upper limits at 95% CL

Combine v11.1.0, AsymptoticLimits, blind.
Datacard signal rate: 0.001.

Quantile      cat0         cat1         combined
2.5%          1.043e-4     1.838e-4     0.900e-4
16%           1.395e-4     2.944e-4     1.204e-4
50%           1.963e-4     4.238e-4     1.694e-4
84%           2.808e-4     5.945e-4     2.478e-4
97.5%         3.894e-4     7.979e-4     3.481e-4

Previous reconstruction: 1.680e-4
Hrare reconstruction:    1.694e-4
Relative difference: +0.83%

The expected sensitivity is approximately preserved.
The comparison is preliminary and not yet fully harmonized.

## Production locations

MIT:
  /work/submit/eferrand/Analysis/Hrare_output/

CERN:
  /eos/user/e/eferrand/Work/Hrare_HPhi2024_fit/

Web plots:
  /eos/user/e/eferrand/www/eferrand/HZMesonGamma/HPhi/Hrare/

## Pending validation

- [ ] Enable and validate scale factors.
- [ ] Verify integrated luminosity: 108.95 vs 109.82 fb-1.
- [ ] Verify ggH cross section and MC normalization.
- [ ] Use expected background in BDT significance optimization.
- [ ] Review SR/CR overlap: 9 events in the training sample.
- [ ] Review blinding of the 130-131 GeV histogram bin.
- [ ] Review overall blinding implementation.
- [ ] Correct obsolete cutflow counters and printed mass ranges.
- [ ] Investigate Chebychev + Exp fit status=1 in cat0.
- [ ] Investigate signal fit chi2/ndof=2.14 in cat1.
- [ ] Validate background models and systematic uncertainties.
- [ ] Validate BDT overtraining.
- [ ] Check candidate selection differences with Hrare.
- [ ] Consolidate plotting and fit path configuration.
- [ ] Extend integration to HRho, HKst, HDst, ZPhi and ZRho.
- [ ] Extend to VBF and 2022-2023 datasets.

## Environment notes

MIT:
  conda activate envname

CERN:
  cmsenv
  export PYTHONPATH="$CMSSW_BASE/src/cmsstyle/src:$PYTHONPATH"

Keep the original downstream analysis logic unchanged wherever possible.

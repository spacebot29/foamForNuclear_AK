# Validation results

- Date: 2026-12-20 13:10
- Commit: 41f287232
- OpenFOAM: v2606, linux64GccDPInt32Opt
- Run: tutorials/verificationAndValidation/Allrun validation
- Result: 0 failed

| case | result | time (s) |
|:-----|:-------|---------:|
| validation/thermalHydraulics/2D_FFTF | passed | 4731 |
| validation/thermalHydraulics/2D_KNS37-L22 | passed | 454 |
| validation/thermalHydraulics/PSBT_testSeries1 | passed | 30 |

## validation/thermalHydraulics/2D_FFTF

```
check                                                        value         reference   tolerance  result
steady state ended normally                                      0                 0     0.0e+00  passed
transient ended normally                                         0                 0     0.0e+00  passed
power at 10 s [W]                                     85693631.055          82847000 2.0e-01 rel  passed
power at 30 s [W]                                    38493454.7813          42483000 2.0e-01 rel  passed
power at 60 s [W]                                    21902576.8958          24834000 2.0e-01 rel  passed
power at 90 s [W]                                     13878973.387          15524000 2.0e-01 rel  passed
power at 120 s [W]                                   10096876.6853          10795000 2.0e-01 rel  passed
power at 180 s [W]                                   6995724.86383           7239000 2.0e-01 rel  passed
power at 240 s [W]                                   5776877.18716           5710000 2.0e-01 rel  passed
power at 280 s [W]                                   5271550.02453           5083000 2.0e-01 rel  passed
net reactivity at 10 s [$]                         -0.657398272543             -0.63     2.5e-01  passed
net reactivity at 30 s [$]                         -0.823174000981              -0.7     2.5e-01  passed
net reactivity at 60 s [$]                         -0.837893830222             -0.73     2.5e-01  passed
net reactivity at 90 s [$]                         -0.856270219729             -0.77     2.5e-01  passed
net reactivity at 120 s [$]                        -0.781916169432             -0.75     2.5e-01  passed
net reactivity at 180 s [$]                        -0.534490424194             -0.55     2.5e-01  passed
net reactivity at 240 s [$]                        -0.335590906854             -0.44     2.5e-01  passed
net reactivity at 280 s [$]                        -0.245829476982             -0.37     2.5e-01  passed
primary mass flow at 10 s [kg/s]                     915.651514898     885.400992822 1.5e-01 rel  passed
primary mass flow at 30 s [kg/s]                     350.375456979     337.301264227 1.5e-01 rel  passed
primary mass flow at 60 s [kg/s]                     143.429323617     142.739055308 1.5e-01 rel  passed
primary mass flow at 90 s [kg/s]                     78.9024024634     71.7316939625 1.5e-01 rel  passed
primary mass flow at 180 s [kg/s]                     57.211576568     55.9495389095 1.5e-01 rel  passed
primary mass flow at 240 s [kg/s]                    54.5169651185     51.4010800988 1.5e-01 rel  passed
primary mass flow at 280 s [kg/s]                    53.0498710455     50.8050041815 1.5e-01 rel  passed

25 passed, 0 failed
```

## validation/thermalHydraulics/2D_KNS37-L22

```
check                                                        value         reference   tolerance  result
run ended normally (exit status)                                 0                 0     0.0e+00  passed
normalised inlet flow 2 s after the trip            0.543407180524    0.537768506158     3.0e-02  passed
normalised inlet flow 4 s after the trip            0.359298188636    0.364551304267     3.0e-02  passed
normalised inlet flow 6 s after the trip            0.262654832589    0.262529643688     3.0e-02  passed
start of boiling after the trip [s]                       6.114207      6.2579925166     5.0e-01  passed
first inlet flow reversal after the trip [s]         9.36634260049     9.48697269801     5.0e-01  passed

6 passed, 0 failed
```

## validation/thermalHydraulics/PSBT_testSeries1

```
check                                                        value         reference   tolerance  result
run 1.1222: ended normally (exit status)                         0                 0     0.0e+00  passed
run 1.1222: void fraction                           0.104279779834             0.142     2.0e-01  passed
run 1.1223: ended normally (exit status)                         0                 0     0.0e+00  passed
run 1.1223: void fraction                           0.214529582658             0.332     2.0e-01  passed
run 1.2211: ended normally (exit status)                         0                 0     0.0e+00  passed
run 1.2211: void fraction                          0.0756861867637             0.038     2.0e-01  passed
run 1.2221: ended normally (exit status)                         0                 0     0.0e+00  passed
run 1.2221: void fraction                         0.00326495160762             0.048     2.0e-01  passed
run 1.2223: ended normally (exit status)                         0                 0     0.0e+00  passed
run 1.2223: void fraction                           0.256467337559             0.311     2.0e-01  passed
run 1.2237: ended normally (exit status)                         0                 0     0.0e+00  passed
run 1.2237: void fraction                           0.350712161512              0.44     2.0e-01  passed
run 1.2422: ended normally (exit status)                         0                 0     0.0e+00  passed
run 1.2422: void fraction                            0.21459141765             0.182     2.0e-01  passed
run 1.2423: ended normally (exit status)                         0                 0     0.0e+00  passed
run 1.2423: void fraction                           0.357825748098             0.508     2.0e-01  passed
run 1.4311: ended normally (exit status)                         0                 0     0.0e+00  passed
run 1.4311: void fraction                           0.240949265133             0.215     2.0e-01  passed
run 1.4312: ended normally (exit status)                         0                 0     0.0e+00  passed
run 1.4312: void fraction                           0.514119508541             0.566     2.0e-01  passed
run 1.4325: ended normally (exit status)                         0                 0     0.0e+00  passed
run 1.4325: void fraction                           0.350395137872             0.335     2.0e-01  passed
run 1.4326: ended normally (exit status)                         0                 0     0.0e+00  passed
run 1.4326: void fraction                           0.479357535911             0.531     2.0e-01  passed
mean error of the void fraction                   -0.0404851155718                 0     5.0e-02  passed
sample standard deviation of the errors            0.0601547943596                 0     8.0e-02  passed

26 passed, 0 failed
```

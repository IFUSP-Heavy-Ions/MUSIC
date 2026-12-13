#!/usr/bin/env python3

import numpy as np


# Column sums for the bundled CI configuration, using the IPGlasma event and
# hotQCD table fetched by RunAutoTest.sh. From revision 524c127, except the
# numbers that moved by 1e-9 to 4e-8 when the frozen vacuum cells got the W
# and Pi regulators (96acbed): those are from 96ce213, whose run is
# 30 times closer to the run with vacuumSkipEnergy 0 (1.4e-9 against 4.4e-8).
target_sums = {
    "eccentricities_evo": [
        64.8, 3.722409746, 1.2120667036, 7.0194025494, 8.3067164154,
        2.0335917911, 11.589587073, 1.4446888006, 4.5391931719, 2.0349920533,
        4.6554529709, 23.760717875, 2.5402724894, 25.30320361, 14.415169907,
    ],
    "inverse_Reynolds_number": [
        64.8, 24.272490425, 2.9238256434, 86.00236429, 23.591850805,
    ],
    "momentum_anisotropy": [
        64.8, 2.359659758, 0.51072556818, 0.42426633135, 0.11829992082,
        0.39151754808, 0.11819216449, 8.8868456419, 3.9010497624, 8.1036695567,
        3.8462676093, 8.14762754, 3.8796610186, 1.558294233, 1.1968566795,
        1.4162378548, 1.2107502213, 1.4244100016, 1.2941102865,
    ],
    "meanpT_estimators": [
        64.8, 206216.04645, 50991.755522, 4187.2623166, 801.80246801,
    ],
}

failed = False
for name, target in target_sums.items():
    filename = f"{name}_eta_-0.5_0.5.dat"
    data = np.loadtxt(filename)
    if data.shape != (81, len(target)) or not np.isfinite(data).all():
        raise SystemExit(f"{filename} has an unexpected shape or nonfinite values")

    sums = np.sum(np.abs(data), axis=0)
    for column, (expected, actual) in enumerate(zip(target, sums), start=1):
        diff = abs(actual - expected) / expected
        if diff > 1e-8:
            print(f"{filename}, column {column}: expected {expected:.12g}, "
                  f"got {actual:.12g} (relative difference {diff:.6e})")
            failed = True

raise SystemExit(int(failed))

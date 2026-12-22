"""Run python -B profile_audit.py to audit the calcium stacks offline.

The flux changes are high minus low at pixel 823 (866.575 nm). Positive
changes mean a shallower absorption core. Quoted errors are formal pixel
errors only. The prediction uses the low stack, so those two fluxes are
correlated. Group intersections count distinct Gaia transit IDs.
"""
import numpy as np

import twins


def main():
    groups = {}
    for geometry, catalogue in (("Local", False), ("OpenOrbit", True)):
        spectra = twins.splits(catalogue)
        for sign in ("plus", "minus"):
            split = spectra[sign].abs()
            low = set(split.index[split < 5])
            high = set(split.index[split >= 20])
            groups[geometry, sign] = low, high
            table = twins.calcium(sign, catalogue)
            assert (len(low), len(high)) == (table.attrs["n_low"], table.attrs["n_high"])
            core = table.iloc[len(table) // 2]
            # Recompute observed stack values directly from the selected rows.
            for label, ids in (("low", low), ("high", high)):
                rows = spectra[spectra.index.isin(ids)]
                weights = rows.median_error.to_numpy() ** -2
                weights /= weights.sum()
                np.testing.assert_allclose(
                    [weights @ rows.flux823, np.linalg.norm(weights * rows.flux_error823)],
                    [core[label], core[label + "_err"]],
                )
            print(f"{geometry} {sign}: {table.attrs['usable']}/{len(spectra)} usable,"
                  f" low {len(low)}, high {len(high)}")
            for label in ("low", "high", "twin"):
                print(f"  {label}: {core[label]:.6f} +/- {core[label + '_err']:.6f}")
            print(f"  high minus low: observed {core.high - core.low:+.6f},"
                  f" predicted {core.twin - core.low:+.6f}")
        plus, minus = groups[geometry, "plus"], groups[geometry, "minus"]
        print(f"{geometry} plus/minus overlap: low {len(plus[0] & minus[0])},"
              f" high {len(plus[1] & minus[1])}")
    for sign in ("plus", "minus"):
        local, catalog = groups["Local", sign], groups["OpenOrbit", sign]
        print(f"Local/OpenOrbit {sign} overlap: low {len(local[0] & catalog[0])},"
              f" high {len(local[1] & catalog[1])}")


if __name__ == "__main__":
    main()

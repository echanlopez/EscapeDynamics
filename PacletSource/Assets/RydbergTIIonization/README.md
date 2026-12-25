# Ionization channel of a Rydberg atom near a topologically insulating surface

Codes and data of the article

> E. Chan-López and A. Martín-Ruiz, *Ionization channel of a Rydberg hydrogen atom near a topologically insulating surface* (2026).

The model is that of A. Martín-Ruiz and E. Chan-López, EPL **119**, 53001 (2017), [doi:10.1209/0295-5075/119/53001](https://doi.org/10.1209/0295-5075/119/53001), in the sector $l_z = 0$ and with the coupling convention of that letter.

## Contents

| Path | Purpose |
|---|---|
| `src/escape_map.c` | escape-time maps on the Poincaré section, fourth-order symplectic integrator |
| `src/section_orbit.c` | classification of a single orbit at $\xi = -0.5$ |
| `scripts/MakeFigures.wl` | the five figures of the article |
| `scripts/saddle_checks.py` | saddle point, its Hessian and the regularized linearization |
| `scripts/periodic_orbits.py` | unstable periodic orbits over the saddle and phase-space flux |
| `scripts/flux_check.py` | ionized fraction from injected electrons, $J\langle N\rangle/\mu(\Sigma)$ |
| `scripts/island_edge.py` | edge of the vibrational island on $v = 0$ |
| `data/` | data of the figures and log of the convergence tests |

## Escape maps

```bash
gcc -O3 -march=native -ffast-math -fno-finite-math-only -o escape_map src/escape_map.c -lm
# xi  kappa  g  N  smax  ds  detection plane  saddle  output
./escape_map -1 0.6000021300428405 1.45946e-5 300 40 0.01 -0.9 -0.7393036774500943 map.bin
# fraction=0.256883
```

The header of `escape_map.c` documents the arguments and the binary output. A C compiler is needed only for this program; the paclet itself does not require it.

| Material | `kappa` | `g` | saddle |
|---|---|---|---|
| TlBiSe₂, $b = 10^4$ a.u. | `0.6000021300428405` | `1.45946e-5` | `-0.7393036774500943` |
| Critical coupling | `0.8` | `0.0031622776601683794` | `-0.7140090286704277` |

## Data

- `map_xi-1_short.csv`, `map_xi-0.5_short.csv`: maps of TlBiSe₂ up to $s = 40$ (inclusive grid).
- `map_k06_long.csv`, `map_k08_long.csv`: maps at $\xi = -0.5$ up to $s = 10240$ (centred cells).
- `fraction_two_times.csv`: columns $\kappa$, $\xi$, $F(s \le 40)$, $F(s \le 640)$.
- `survival_long.csv`: columns $\tilde t$ and $P$ for $(\kappa, \xi) = (0.6, -1)$, $(0.6, -0.5)$, $(0.8, -0.5)$; `-1` marks times beyond the integration.

In the maps, rows run over $p_v$ and columns over $v$; `-1` is outside the allowed region and `-2` has not ionized.

The Python scripts need NumPy, SciPy and SymPy.

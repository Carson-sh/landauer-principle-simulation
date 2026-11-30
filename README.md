# Can a Python-Based Stochastic Simulation Reproduce the Experimental Verification of Landauer's Principle?

This repository contains a computational investigation of Landauer's principle using a one-dimensional Brownian-particle model of a one-bit memory.

## Research question

Can a Python-based stochastic simulation reproduce the experimental verification of Landauer's principle reported by Bérut et al. (2012), and how closely do the simulated results agree with the theoretical Landauer limit?

## Model overview

The memory is represented by a Brownian particle in a quartic double-well potential:

\[
U_0(x)=ax^4-bx^2, \qquad b=2a.
\]

For the reference value \(a=8\), the minima are at \(x=\pm1\), and the barrier height is \(8k_BT\). An externally controlled tilt is added through \(U_{\mathrm{tilt}}(x)=-\lambda x\), giving the total force

\[
F(x)=-4ax^3+2bx+\lambda.
\]

The particle evolves according to the overdamped Langevin equation, integrated with the Euler–Maruyama method:

\[
x_{t+\Delta t}=x_t+\frac{F(x_t,t)}{\gamma}\Delta t+
\sqrt{\frac{2k_BT\Delta t}{\gamma}}\,\xi_t.
\]

The erasure protocol has four stages: lower the barrier, increase the tilt, restore the barrier while holding the tilt, and finally remove the tilt. The heat-like work integral is evaluated using the midpoint (Stratonovich) force convention.

## Final reported results

The final reported experiment used \(\tau=50\), 20 independent runs, and 1,000 particles per run.

| Quantity | Result |
|---|---:|
| Mean integrated heat | 0.730854 \(k_BT\) |
| Standard deviation across runs | 0.029586 \(k_BT\) |
| Standard error of the mean | 0.007639 \(k_BT\) |
| Erasure success rate | 96.74% |
| Landauer limit, \(\ln 2\) | 0.693147 \(k_BT\) |
| Difference from the Landauer limit | 5.44% |

These are the reported results from the research project. They are recorded here as reference values; running the included implementation may not reproduce them exactly unless all details of the original simulation implementation and random seeds are identical.

## Important interpretation and limitation

The simulation integrates the force from the full time-dependent potential, including both the double-well/barrier force and the external tilt. The heat accounting in Bérut et al.'s experiment focuses on the externally controlled tilt contribution, while barrier modulation is treated differently. Therefore, the simulated integral is not strictly identical to the experimental heat definition. The comparison with the Landauer limit should be interpreted as an approximate computational comparison, not an exact quantitative reproduction of the experiment.

## Files

- `simulation.py` — vectorized Euler–Maruyama simulation and heat integration.
- `results/final_results.csv` — final reported summary statistics.
- `requirements.txt` — Python dependencies.

## Run the simulation

Python 3.10 or later is recommended.

```bash
python -m pip install -r requirements.txt
python simulation.py
```

Optional arguments:

```bash
python simulation.py --runs 20 --particles 1000 --tau 50 --seed 2026
```

The script prints the mean heat, standard deviation, standard error, success rate, and relative difference from \(k_BT\ln 2\).

## References

1. Bérut, A., Arakelyan, A., Petrosyan, A., Ciliberto, S., Dillenschneider, R., & Lutz, E. (2012). Experimental verification of Landauer's principle linking information and thermodynamics. *Nature, 483*, 187–189. https://doi.org/10.1038/nature10872
2. Landauer, R. (1961). Irreversibility and heat generation in the computing process. *IBM Journal of Research and Development, 5*(3), 183–191. https://doi.org/10.1147/rd.53.0183
3. Parrondo, J. M. R., Horowitz, J. M., & Sagawa, T. (2015). Thermodynamics of information. *Nature Physics, 11*, 131–139. https://doi.org/10.1038/nphys3230

# Oscillating Bubble (2D axisymmetric, all-Mach pressure projection)

A validation of surface tension on an axisymmetric grid (`cyl_coord = T`). A gas bubble of radius R in a liquid (density ratio
1000) starts at rest as a spheroid of semi-axes \f$R(1 + \epsilon)\f$ along the axis and \f$R(1 - \epsilon/2)\f$ across it, the n = 2 shape mode
with \f$\epsilon = 0.05\f$, and oscillates about its sphere. For small amplitude the difference of the semi-axes follows
\f$\frac{3}{2} \epsilon R \cos(\omega t) e^{-\beta t}\f$, with Lamb's frequency of a spherical interface,

\f[ \omega^2 = \frac{n(n + 1)(n - 1)(n + 2) \sigma}{((n + 1) \rho_g + n \rho_l) R^3}, \f]

and the viscous decay of a bubble's irrotational mode, \f$\beta = (n + 2)(2n + 1) \nu_l / R^2\f$. Half of the bubble is simulated, 32 cells
per radius, with a symmetry plane at x = 0 and the axis at r = 0. The liquid is a stiffened gas with sound speed 100 and the
bubble an ideal gas (sound speed ~370) against flow speeds of ~0.1, so the projection steps at the capillary limit. The reference
pressure, 100, keeps the bubble's breathing mode near \f$\omega \approx 20\f$, well above the shape mode, so the two do not exchange energy.

```shell
./mfc.sh run examples/2D_axisym_oscillating_bubble_projection/case.py -n 16
```

`result.png` shows the validation result: the difference of the bubble's semi-axes over five periods (symbols) against the
linear theory (line).

<img src='result.png' height='MAX_HEIGHT'/>

The measured frequency, from the zero crossings of the axis difference, is 3.463 against Lamb's 3.462 (+0.04%), and the decay
rate fitted to the peaks is 0.233 against 0.200. The bubble's volume changes by 4e-4 over the run. At 16 cells per radius the
frequency is 5.6% high.

`check_oscillation.py` reads the finished run and prints these values. It exits 1 if the frequency is farther than `--tol`
(default 2 %) from Lamb's.

    python3 examples/2D_axisym_oscillating_bubble_projection/check_oscillation.py examples/2D_axisym_oscillating_bubble_projection

## Static bubble

With `--eps 0` the bubble starts as a sphere at its Laplace pressure, \f$p_0 + 2\sigma/R\f$, and should stay at rest. `laplace.png` shows
the pressure along the axis after two periods of the shape mode against Laplace's law, and the largest speed over the capillary
velocity \f$\sqrt{\sigma / (\rho_l R)}\f$, at 16, 32 and 64 cells per radius.

<img src='laplace.png' height='MAX_HEIGHT'/>

The pressure jump is within 0.5%, 0.2% and 0.2% of \f$2\sigma/R\f$. The spurious currents are largest in the gas beside the axis.
`--model stress` runs the capillary stress tensor instead of the balanced-force model: at 12 cells per radius its jump is 3%
high and its spurious currents in the gas reach 7 capillary velocities, against 0.9% and 0.9.

    ./mfc.sh run examples/2D_axisym_oscillating_bubble_projection/case.py -n 16 -- --eps 0 --periods 2
    python3 examples/2D_axisym_oscillating_bubble_projection/check_laplace.py examples/2D_axisym_oscillating_bubble_projection

The scripts import `mfc.viz` (`PYTHONPATH=toolchain` and the interpreter of `build/venv`).

# Natural Convection from a Heated Cylinder: Ra–Nu Analysis

This project investigates how heat transfer from a heated horizontal cylinder (an Ohmic resistor submerged in a Perspex block of water) scales with the strength of natural convection. The Nusselt number (Nu) is plotted against the Rayleigh number (Ra) and compared with the Churchill–Chu correlation, which predicts Nu ∝ Ra^0.25 for laminar flow.

## Background
The Rayleigh number, Ra = gβΔT D³/(να), measures how strongly buoyancy drives convection. Warmer water near the resistor is less dense and rises, while viscosity (ν) and heat diffusion (α) resist the motion. It depends on the temperature difference between the resistor surface and the surrounding water (ΔT), how much water's density changes with temperature (β), and the resistor's diameter (D), since the flow rises around the cylinder from below to above.

The Nusselt number, Nu = hD/k, measures how much more heat is transferred by convection than conduction alone would carry across the same distance. h = P/(AΔT) is the heat transfer coefficient, where P is the power of the supply and A is the resistor's surface area. k is water's thermal conductivity.

For laminar flow around a horizontal cylinder, the Churchill–Chu correlation predicts Nu from Ra and the Prandtl number, giving roughly Nu ∝ Ra^0.25 in this range.

## Method
Two thermocouples were submerged in the water. One measured the resistor's surface temperature taped onto the bottom side of the resistor; the other measured the ambient temperature to the side of the resistor, its exact distance was not recorded (see Known issues below). Both readings were taken once the temperature stopped changing (steady state), about 10 minutes after each power change. Power was set by adjusting the supply's voltage and current, with P = VI read from the display. The difference between them is ΔT, and their average is the film temperature.

Using documented water properties (see Credits below), a function (interp_coeffs) uses np.interp to return the array of water properties for Ra and Nu in each film temperature recorded in lab. The following demonstrates the formulas for the two numbers:

```
h = P / (πDL·ΔT)
Nu = hD/k
Ra = gβΔT D³/(να)
```

log(Ra) is then plotted against log(Nu), and linregress from scipy.stats is used to obtain a value for the slope of the log-log fit. This is to be compared with its expected value according to the Churchill-Chu relation.

## Results
![Nu vs Ra](figures/nu_ra.png)

Fitted exponent: n = 0.58 ± 0.06 (expected ≈ 0.25).

Nu/Nu_CC rises from 1.0 at 0.5W to about 1.5 at 2.5W, suggesting that ΔT is underestimated increasingly at higher power, likely due to ambient warming near the ambient probe.

## Known issues
- Thermocouples were not calibrated. ΔT uncertainty reaches about 70% at 0.5W.
- Original lab records were lost, so uncertainties are assumed.
- Taping the surface thermocouple to the bottom of the resistor (its surface's coolest region) means that the reading almost always underestimates T_surface, hence also ΔT, causing Nu to sit above theory overall. The tape may also insulate the probe, taking up some of the water's thermal energy, which further lowers the measured T_surface. This mainly affects the prefactor intercept C rather than the slope n.
- The ambient reading rose from 21.5 to 23.6°C across runs as power input was raised. If this is due to warm water reaching the far-field ambient probe or the tank heating up in general, then that suggests ΔT is underestimated more at higher power levels, making slope n bigger. This is the most likely factor for discrepancy.
- Steady state: allowing only about 10 minutes per power level was not verified with a temperature-time calibration.
- Assumed uncertainties: ±1 °C per thermocouple, ±0.02 mm calipers, ±1 mm submerged length, ±2% power (typical instrument values, not measured).
- Power was read from the power display instead of e.g. multimeters, so losses in the leads are not considered.
- Fit: unweighted, based on only five points over a narrow Ra range (about 1.5-4.5 × 10⁴).
- The optical (Schlieren) analysis part of the project is not yet included here.

## How to run

```
pip install -r requirements.txt
python 02_ra_nu_electrical.py
```

## Credits
Year 1 summer project at Imperial College London, carried out by a team of four:
Bryan Chow, Nathan Olivar, Anson Goh, Eunbi Kang

The experiment was designed and run jointly. Analysis code by Bryan Chow, written with AI assistance and then reviewed and rewritten.

Incropera, DeWitt, Bergman & Lavine, Fundamentals of Heat and Mass Transfer, Table A.6.
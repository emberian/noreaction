# GPT-6.2 Astra: negative-ADM pocket lane, pass-1 final report

The worker's closing message for pass 1 (commits 6e6aec8, eed204b on wave2/neg-mass-pocket), copied verbatim from its run. Pass 2 ended on a usage limit before a closing message.

**The contraction can reach the throat with zero proper negative mass.** The radius first grows beyond the 50 m interior to an equator with positive Misner–Sharp mass. From there, a nonnegative-density cap can feed a contracting branch that reaches the throat smoothly. The negative mass density can be confined entirely to the outer flare-out.

For a **0.5 pm throat, 1 pm exterior, and \(10^9\) kg hull**, the sharp infimum and the two certified constructions give:

| Quantity | Proper negative mass |
|---|---:|
| Exact variational infimum, rounded | \(3.9440835\times10^{14}\) kg |
| Smooth near-optimal pocket | \(3.9458258\times10^{14}\) kg |
| Smoothed classical \(n=80\) pocket | \(6.9010112\times10^{29}\) kg |

The smooth example is **0.0442% above the infimum**. It still requires \(1.348\times10^{29}\) kg of positive proper mass and violates the radial NEC. The proof covers profiles with arbitrarily many turn-arounds. Allowing the throat radius to shrink drives the infimum to zero at fixed hull mass, refuting the proposed universal \(M_-\ge M_{\rm hull}\) bound.

The **two-body constraint solution** recovers a positive binding shift of \(7.42616\times10^{-12}\) kg for isolated masses \(\pm10^9\) kg at 100 m separation. I derived the exact neutralizing offset for the specified density model and checked both tuned and untuned data against the nonlinear PDE and its ADM volume integral.

The **relativistic flight calculation** reaches \(0.84c\), coasts, and brakes to rest. For the specified conserved rod stress, the boost radiates \(5.745\times10^{-34}\) J and the full trip radiates \(1.149\times10^{-33}\) J. This is a linearized-gravity result for an explicit coupling model. The evolution and stability of a self-gravitating magnetic pocket require a material stress law beyond the initial data.

All six spherical Arb certifications passed, along with the SciPy/mpmath fallback, nonlinear constraint checks, and radiation convergence check. The [derivation and certificate tables](docs/negative-mass-pocket-drive.md) and [verification CLI](src/bondi_pocket_drive.py) are committed locally as `6e6aec8` and `eed204b` on `wave2/neg-mass-pocket`. The worktree is clean and unpushed.

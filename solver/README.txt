onePhaseMixtureFoam
===================

onePhaseMixtureFoam (OpenFOAM v2212) with optional per-cell capillary hysteresis (dpcHyst),
the corrected U reconstruction and a selectable bulk-viscosity law (changes of 2026-10-18),
and pc/dpcdSw evaluated in the limited Sw (change of 2026-10-22); see below.

Name (2026-11-12): until then this solver was onePhaseMixtureHystFoam (folder
Overshoot/onePhaseMixtureHystFoam, executable onePhaseMixtureHystFoam). The folder was copied
here and only the name was changed: onePhaseMixtureHystFoam.C -> onePhaseMixtureFoam.C, Make/files
and the comments. The code is the same. The earlier onePhaseMixtureFoam, without the changes
below, is in Overshoot/onePhaseMixtureFoam_latest. Older notes and file names (the .diff files
and onePhaseMixtureHystFoam.zip below) keep the old name.

Build (OpenFOAM v2212 environment loaded):
    cd onePhaseMixtureFoam && wmake
The executable goes to $FOAM_USER_APPBIN/onePhaseMixtureFoam.

Keys in constant/porousProperties, dictionary "coefficients":
    hysteresis  yes;       // default no
    hystSpan    0.05;      // Sw drop below the top of the scanning band (SwRef) over which a cell moves
                           // from the wetting to the drainage curve (default 0.02)
    nDr  ...; pc0Dr ...;   // main drainage curve (van Genuchten, m = 1 - 1/n)
    SeMax       1.0;       // the solver reads SeMax (default 0.999), not Smax
    SwCap       0.99;      // upper limit of Sw in pc and dpcdSw (default 0.99; Sr < SwCap < 1)

Keys in constant/thermophysicalProperties, mixture/transport:
    zetaModel   exponential;   // constant (default) | exponential | dpcdSw | oneMinusSw
    zetaCoeff   178;           // [Pa s]
    alpha       3.0;
    beta        0;             // used by dpcdSw only
  with
    constant      zeta = zetaCoeff
    exponential   zeta = zetaCoeff*(1 + alpha*exp(0.5*alpha*Se/max(1 - Se, Sr)))
    dpcdSw        zeta = zetaCoeff*(1 + alpha*(pc0Im/mag(dpcdSw))^beta)
    oneMinusSw    zeta = zetaCoeff*max(1 - Sw, SeMin)^alpha

Fields written when hysteresis is on: SwRef (read on restart; SwMax before 2026-10-22), hystRegime, dpcHyst.
Changes against the earlier onePhaseMixtureFoam (now onePhaseMixtureFoam_latest): updateHysteresis.H (new), createPorousFields.H,
updatePorousFields.H, SwEqn.H, and #include "upwind.H" in the .C file.

Changes of 2026-10-18 (TESTS/hysteresis_tests/profile_tests/onePhaseMixtureHystFoam_profileTests.diff;
reverse with  patch -R -p1 < that file):
  1. SwEqn.H: the U update divides the saturation fluxes by Swf,
         U = HbyA + rAU*reconstruct((phig + (SwEqn.flux() + phiHyst)/SwfPos)/rhorAUf)
     (phig + SwEqn.flux()/SwfPos without hysteresis), SwfPos = max(Swf, 1e-6).
     SwEqn.flux() and phiHyst carry the factor Sw; without it U is the velocity that
     transports Sw. The Sw equation and phi are unchanged.
  2. updateZeta.H (new), included by createFields.H and updatePorousFields.H: zetaModel.
     The old commented "exponential" with zetaFunc/alphaFunc (rescaled by the inlet Sw and U)
     is not used.
  3. UEqn.H: with momentumPredictor yes the predictor is driven by the same force as the
     U update, dpcdSwf*snGrad(Sw) plus snGrad(dpcHyst) with hysteresis.

Changes of 2026-10-22 (all four in TESTS/hysteresis_tests/profile_tests/onePhaseMixtureHystFoam_2026-10-22.diff,
against Overshoot/onePhaseMixtureHystFoam.zip):

  1. pc and dpcdSw from the same saturation. Before, pc (and the drainage pc of the hysteresis gap)
  came from Se, while dpcdSw = computedPcdSw(Sw), without the factor 1/(SeMax - Sr), i.e. dpcdSw
  was not the derivative of pc; and a cell at Sw >= 1 stopped the run with a floating point
  exception in computedPcdSw. Now:
      Swc    = max(min(Sw, SwCap), Sr)          (new field, createPorousFields.H)
      pc     = computePc(Swc),  pcDr = computePc(Swc) of the drainage curve
      dpcdSw = computedPcdSw(Swc) + dpcdSwSmall, then the dpcdSwMin/dpcdSwMax limits
      Kr     = computeKr(Se) + KrSmall          (unchanged)
  Files: createPorousFields.H (SwCap, Swc, initial pc/dpcdSw), updatePorousFields.H,
  updateHysteresis.H, vanGenuchten.H (comments only), brooksCorey.H (same rule; its
  computedPcdSw had a wrong exponent, -1/(lambda - 1) instead of -(1 + 1/lambda)).
  Between Sr and SwCap the slope is the one used before, so runs without hysteresis are unchanged
  while Sw stays below SwCap.

  2. Play-type memory of the hysteresis band (updateHysteresis.H, createPorousFields.H).
     The field SwMax (all-time maximum) is replaced by SwRef, the top of the scanning band:
         SwRef = min(max(SwRef, Sw.oldTime()), Sw.oldTime() + hystSpan)
         r     = (SwRef - Sw)/hystSpan,  hystRegime = 1 - clip(r, 0, 1)   (rest unchanged)
     SwRef is pushed up while a cell wets beyond it and pulled down to Sw + hystSpan while it
     drains beyond the band. A cell that re-wets is back on the wetting curve after a rise of
     hystSpan, and its next drainage starts from that new, possibly lower, maximum. Before, a
     drained cell stayed on the drainage curve until it came back within hystSpan of its all-time
     maximum. Without re-wetting (constant inflow) the two give the same results.
     SwRef is written and read on restart; a restart from a run that wrote SwMax starts from it.

  3. phi consistent with U, Swf from the new Sw (SwEqn.H, updatePorousFields.H). After the solve:
         Sw.relax();  Swf = interpolate(Sw);
         phiCap = (SwEqn.flux() + phiHyst)/max(Swf, 1e-6)
         phi = phiHbyA + phiCap;   U = HbyA + rAU*reconstruct((phig + phiCap)/rhorAUf)
     Before, phi got SwEqn.flux() + phiHyst without the division (so it was not the flux of U),
     and Swf was the face Sw of the previous iterate (updated only in updatePorousFields.H).

  4. Weight of the drainage curve across the band (updateHysteresis.H): w = r (2 - r) instead of
     w = r, with r = clip((SwRef - Sw)/hystSpan, 0, 1):
         hystRegime = 1 - r (2 - r);   dpcHyst = (1 - hystRegime)*gap
         dpcdSwHyst = -2 (1 - r) gap/hystSpan   inside the band
     The scanning line leaves the wetting curve with twice the slope and reaches the drainage
     curve tangentially. With the play rule, draining cells sit at r = 1, where w = r had a kink
     that kept switching the implicit coefficient; r (2 - r) is smooth there. The log line now
     counts cells with hystRegime < 0.5, i.e. r > 0.29.

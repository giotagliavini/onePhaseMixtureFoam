// Per-cell hysteresis update (fields and switch in createPorousFields.H).
// Requires the imbibition pc and Swc of the current iterate (both curves in Swc).
if (hysteresis)
{
    // Top of the scanning band (play-type memory), from the converged Sw of the
    // previous time step: pushed up while the cell wets beyond it, pulled down
    // to Sw + hystSpan while the cell drains beyond the band. A cell that
    // re-wets after draining is back on the wetting curve after a rise of
    // hystSpan, and its next drainage starts from that new, possibly lower,
    // maximum. (Before 2026-10-22: SwMax = max(SwMax, Sw.oldTime()), so a
    // drained cell stayed on the drainage curve until it came back within
    // hystSpan of its all-time maximum.) Repeated calls within a step give the
    // same SwRef.
    SwRef = min(max(SwRef, Sw.oldTime()), Sw.oldTime() + hystSpan);
    SwRef.correctBoundaryConditions();

    // Drop below the top of the band, in units of the band width, and limited to [0, 1]
    const volScalarField rHyst((SwRef - Sw)/hystSpan);
    const volScalarField rBand
    (
        max
        (
            min(rHyst, dimensionedScalar("one", dimless, 1.0)),
            dimensionedScalar("zero", dimless, 0.0)
        )
    );

    // Weight of the drainage curve w = r (2 - r) (2026-10-22; before: w = r):
    // steep departure from the wetting curve, tangential arrival on the
    // drainage curve (zero slope at r = 1, where draining cells sit with the
    // play rule). hystRegime = 1 - w: 1 = wetting curve, 0 = drainage curve.
    hystRegime = 1.0 - rBand*(2.0 - rBand);
    hystRegime.correctBoundaryConditions();

    // Capillary pressure on the main drainage curve
    volScalarField pcDr("pcDr", pc);
    if (porousModel == "vanGenuchten")
    {
        vanGenuchten vgDr(mDr, nDr, lDr, pc0Dr);
        pcDr = vgDr.computePc(Swc);
    }
    else if (porousModel == "brooksCorey")
    {
        brooksCorey bcDr(lambdaDr, etaDr, pcdDr);
        pcDr = bcDr.computePc(Swc);
    }

    // Branch offset: zero while wetting, pcDr - pc once fully drained.
    // The drainage curve may not lie below the wetting curve (with nDr > nIm
    // they cross near Sr), otherwise a drained dry cell would expel its water.
    const volScalarField dpcBranch
    (
        max(pcDr - pc, dimensionedScalar("zero", dimPressure, 0.0))
    );
    dpcHyst = (1.0 - hystRegime)*dpcBranch;
    dpcHyst.correctBoundaryConditions();

    // Its Sw-derivative from the weight inside the scanning band (<= 0):
    // dw/dr = 2 (1 - r), dr/dSw = -1/hystSpan
    dpcdSwHyst = -pos(rHyst)*pos(1.0 - rHyst)*2.0*(1.0 - rBand)*dpcBranch/hystSpan;
    dpcdSwHyst.correctBoundaryConditions();

    Info<< "Hysteresis: cells mostly on the drainage curve (Regime < 0.5) = "
        << gSum(neg(hystRegime.primitiveField() - 0.5))
        << "  Min(Regime) = " << gMin(hystRegime)
        << "  Max(dpcHyst) = " << gMax(dpcHyst) << endl;
}

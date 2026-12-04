
Info<< "------------- UPDATING POROUS MODEL VARIABLES -------------" << endl;

// Calculate effective saturation: Se = (Sw - Sr)/(Smax - Sr)
// For typical applications where Smax = 1: Se = (Sw - Sr)/(1 - Sr)
Se = (Sw - Sr)/(SeMax - Sr);

// Apply numerical bounds to prevent division by zero and ensure stability
// Limits Se to range [SeMin, 1-SeMin] for robust van Genuchten evaluation
Se = max(min(SeMax - SeMin, Se), SeMin);

// Water saturation of the capillary curves: pc and dpcdSw (and the drainage pc
// in updateHysteresis.H) are evaluated in Sw limited to [Sr, SwCap]; Kr in Se
Swc = max(min(Sw, SwCap), Sr);

// Face-interpolated saturation Swf: updated in SwEqn.H right after the solve

/*
// Hysteresis detection based on global saturation levels
// This would track whether the domain is in imbibition or drainage
if (gMax(Sw) < (Smax.value() - 0.01))
{
    // Domain saturation is increasing (imbibition phase)
    // Use imbibition parameters (mIm, nIm, pc0Im)
    Regime = 1.0;
}
else if (gMax(Sw) > (Smax.value() + 0.01))
{
    // Domain saturation is decreasing (drainage phase)  
    // Use drainage parameters (mDr, nDr, pc0Dr)
    Regime = 0.0;
}
else
{
    // Near equilibrium or mixed conditions
    // Default to imbibition parameters
    Regime = 1.0; 
}
*/

// Interpolated parameters based on current regime
dimensionedScalar n = Regime * nIm.value() + (1.0 - Regime) * nDr.value();
dimensionedScalar l = Regime * lIm.value() + (1.0 - Regime) * lDr.value();
volScalarField pc0 = Regime * pc0Im + (1.0 - Regime) * pc0Dr;
dimensionedScalar m = Regime * mIm.value() + (1.0 - Regime) * mDr.value();
dimensionedScalar lambda = Regime * lambdaIm.value() + (1.0 - Regime) * lambdaDr.value();
volScalarField pcd = Regime * pcdIm + (1.0 - Regime) * pcdDr;
dimensionedScalar eta = Regime * etaIm.value() + (1.0 - Regime) * etaDr.value();

// Porous quantities update
if (porousModel == "vanGenuchten")
{
    vanGenuchten vg(m, n, l, pc0);

    Kr = vg.computeKr(Se) + KrSmall;
    pc = vg.computePc(Swc);
    dpcdSw = vg.computedPcdSw(Swc) + dpcdSwSmall;
}
else if (porousModel == "brooksCorey")
{
    brooksCorey bc(lambda, eta, pcd);

    Kr = bc.computeKr(Se) + KrSmall;
    pc = bc.computePc(Swc);
    dpcdSw = bc.computedPcdSw(Swc) + dpcdSwSmall;
}
else // porousModel == "none"
{
    Info<< "No porous model - using default values" << nl << endl;
}

// Apply numerical limiters to prevent excessive gradients
dpcdSw = max(min(dpcdSw, dpcdSwMax), dpcdSwMin);

// Interpolate derivative to faces for flux calculations
dpcdSwf = fvc::interpolate(dpcdSw);

// Per-cell hysteresis state (regime and branch offset)
#include "updateHysteresis.H"

// Update Darcy drag coefficient [kg/(m³·s)]
dragTerm = (eps * Sw * mu)/(Kr * Kabs);

// Bulk viscosity from the selected law (zetaModel, see updateZeta.H)
#include "updateZeta.H"
// ===== earlier forms — COMMENTED OUT (kept for reference) =====
// rescaled exponential (zetaFunc, alphaFunc from the inlet state, createFields.H):
//customFunc = exp(alphaFunc * 0.5 * Se / max(1 - Se, Sr));
//zeta = zetaFunc * (1 + alphaFunc * customFunc);
//customFunc = 0.5*(1.0 + tanh((Se - SeC)/dSe));
//zeta = zetaBase + zetaAmp*customFunc;
//customFunc = exp(kZeta * Se / max(1 - Se, Sr));
//zeta = zeta0 + zeta1*customFunc;

//Info << "Exponent function: " <<  gMax(expFunc) << endl;

Info<< "Porous media properties updated successfully" << endl;
Info << "Saturation: " << " Min(S) = " << gMin(Sw) << " Max(S) = " << gMax(Sw) << endl;
Info << "Capillary pressure : " << " Min(pc) = " << gMin(pc) << " Max(pc) = " << gMax(pc) << endl;
Info << "dpcdSw: " << " Min(dpcdSw) = " << gMin(dpcdSw) << " Max(dpcdSw) = " << gMax(dpcdSw) << endl;
Info << "Relative permeability: " << " Min(Kr) = " << gMin(Kr) << " Max(Kr) = " << gMax(Kr) << endl;
Info << "Darcy drag term: " << " Min(Darcy) = " << gMin(dragTerm) << " Max(Darcy) = " << gMax(dragTerm) << endl;
Info << "Sec Viscosity: " << " Min(zeta) = " << gMin(zeta) << " Max(zeta) = " << gMax(zeta) << endl; 
Info << "Velocity from UEqn: " << " Min(U) = " << gMin(U) << " Max(U) = " << gMax(U) << endl;


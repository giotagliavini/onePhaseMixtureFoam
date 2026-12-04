
Info << "SATURATION CORRECTION" << endl;

// Inverse of momentum equation diagonal coefficient 
volScalarField rAU(1.0/UEqn.A());

// Face-interpolated inverse diagonal coefficient
surfaceScalarField rAUf("rAUf", fvc::interpolate(rAU));

// Density-weighted inverse diagonal coefficient at faces
//surfaceScalarField rhorAUf("rhorAUf", fvc::interpolate(rho*rAU)); 
volScalarField rhoRAU("rhoRAU", rho*rAU);
surfaceScalarField rhorAUf("rhorAUf", fvc::interpolate(rhoRAU));
// H/A term with capillary pressure constraint for momentum equation
volVectorField HbyA
(
    "HbyA", 
    constrainHbyA(rAU*UEqn.H(), U, pc)
);

// Gravitational flux contribution
surfaceScalarField phig
(
    "phig", 
    rhorAUf*fvc::interpolate(rho)*(g & mesh.Sf())
); 

// Calculate uncorrected mass flux using Rhie-Chow interpolation
// This prevents pressure-velocity decoupling on collocated grids
surfaceScalarField phiHbyA
(
    "phiHbyA",
    (
        // Convective flux from uncorrected velocity
        fvc::flux(rho*HbyA)
        
        // Time derivative correction for momentum equation
      + MRF.zeroFilter(rhorAUf*fvc::ddtCorr(rho, U, phi))
      
        // Gravitational flux
      + phig
    )
);

// Capillary diffusion coefficient 
volScalarField diffGradSw
(
    "diffGradSw", 
    rho * rAU * dpcdSw * Sw
);
surfaceScalarField diffGradSwf
(
    "diffGradSwf",
    1.0/fvc::interpolate(1.0/diffGradSw)   // harmonic mean
);

// Hysteresis branch offset (createPorousFields.H): implicit part from the
// regime switch plus explicit deferred correction, so that the converged
// capillary flux is rho*rAU*Sw*grad(pc_imbibition + dpcHyst)
// Face mobility rho*rAU*Sw taken from the cell that loses water (upwind with
// respect to the offset gradient), so a nearly dry cell cannot be drained
// below zero by its drained neighbour
surfaceScalarField dirHyst("dirHyst", fvc::snGrad(dpcHyst)*mesh.magSf());
volScalarField mobHyst("mobHyst", rho*rAU*Sw);
surfaceScalarField mobHystf
(
    "mobHystf",
    upwind<scalar>(mesh, dirHyst).interpolate(mobHyst)
);
surfaceScalarField diffHystf
(
    "diffHystf",
    mobHystf*fvc::interpolate(dpcdSwHyst)
);
surfaceScalarField phiHyst
(
    "phiHyst",
    mobHystf*fvc::snGrad(dpcHyst)*mesh.magSf()
  - diffHystf*fvc::snGrad(Sw)*mesh.magSf()
);
// The offset acts between cells only: no extra flux through domain boundaries
forAll(phiHyst.boundaryField(), patchi)
{
    if (!phiHyst.boundaryField()[patchi].coupled())
    {
        phiHyst.boundaryFieldRef()[patchi] = 0.0;
        diffHystf.boundaryFieldRef()[patchi] = 0.0;
    }
}

volScalarField Pe
(
    "Pe",
    (mag(U) * L/mesh.nCells()) / diffGradSw
); 

Info<< "Min. Peclet number = " << gMin(Pe) << " Max. Peclet number = " << gMax(Pe) << endl;

// Make flux relative to moving reference frame if present
MRF.makeRelative(fvc::interpolate(rho), phiHbyA);

// Face-interpolated diffusion coefficient for saturation equation
surfaceScalarField rhorAUfConstrain
(
    "rhorAUfConstrain", 
    rhorAUf*dpcdSwf
);

// Update saturation BCs to ensure flux consistency across domain
// This constrains the saturation field similar to pressure correction
constrainPressure(Sw, rho, U, phiHbyA, rhorAUfConstrain, MRF);

// Convert flux to relative form (remove mesh motion effects)
fvc::makeRelative(phiHbyA, rho, U);

// Construct saturation transport equation
fvScalarMatrix SwEqn
(
    // Temporal term: 
    fvm::ddt(rho, Sw) 
    
    // Convective term: 
  + fvc::div(phiHbyA, Sw)
  
    // Capillary diffusion term: 
  + fvm::laplacian(diffGradSwf, Sw) 
  
    // Source terms (if any)
  ==
    fvOptions(rho, Sw)
);

if (hysteresis)
{
    SwEqn += fvm::laplacian(diffHystf, Sw);
    SwEqn += fvc::div(phiHyst);
}

while (pimple.correctNonOrthogonal())
{
    Info << "PERFORMING SATURATION CORRECTION" << endl;
    
    // Solve the saturation equation
    SwEqn.solve();
      
    // On final non-orthogonal iteration, update fluxes and velocity
    if (pimple.finalNonOrthogonalIter())
    {
        Info << "FLUX AND VELOCITY UPDATE" << endl;

        // Explicitly relax saturation field for stability (before the fluxes,
        // so that phi and U below use the same Sw)
        Sw.relax();

        // Face saturation of the new solution, right after the solve
        Swf = fvc::interpolate(Sw);
        const surfaceScalarField SwfPos
        (
            "SwfPos",
            max(Swf, dimensionedScalar("SwfMin", dimless, 1e-6))
        );

        // Capillary (+ hysteresis) part of the flux. SwEqn.flux() and phiHyst
        // are saturation fluxes: they carry the factor Sw (diffGradSw =
        // rho*rAU*dpcdSw*Sw, mobHyst = rho*rAU*Sw). Divided by Swf they give
        // the flux of the velocity; the same phiCap goes into phi and U, so
        // that phi is the flux of U and U the velocity that transports Sw
        // (1D twin: mf = '1'). Until 2026-10-22 phi got the saturation fluxes
        // without the division.
        surfaceScalarField phiCap("phiCap", SwEqn.flux()/SwfPos);
        if (hysteresis)
        {
            phiCap += phiHyst/SwfPos;
        }

        phi = phiHbyA + phiCap;

        U = HbyA + rAU*fvc::reconstruct((phig + phiCap)/rhorAUf);

        // Ensure velocity boundary conditions are satisfied
        U.correctBoundaryConditions();
        
        // Apply any finite volume source corrections
        fvOptions.correct(U);
    }
}

// Update porous media properties based on new saturation field
#include "updatePorousFields.H"

// Check saturation continuity and mass conservation
#include "saturationContinuityErrs.H"  

// Calculate inner loop convergence residual
scalar innerResidual = 
    (
        fvc::domainIntegrate(mag(Sw - SwPrev)) /
        fvc::domainIntegrate(SwPrev) 
    ).value();
    
// Store current saturation for next iteration
SwPrev = Sw;
      
Info<< "Inner loop saturation residual = " << innerResidual << endl;
if (innerResidual <= 1.0e-6)
{
    Info<< "****************   CONVERGED correction loop   ********************** " << endl;
}

// ************************************************************************* //

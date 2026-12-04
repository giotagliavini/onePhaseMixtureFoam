
Info<< "------------- CREATING POROUS MODEL VARIABLES -------------" << endl;

Info<< "Reading porous models dictionary\n" << endl;
IOdictionary porousProperties
(
    IOobject
    (
        "porousProperties",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ_IF_MODIFIED,
        IOobject::NO_WRITE
    )
);

Info<< "Reading absolute permeability field Kabs [m²]\n" << endl;
volScalarField Kabs
(
    IOobject
    (
        "Kabs",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

Info<< "Reading porosity field eps [-]\n" << endl;
volScalarField eps
(   
    IOobject
    (   
        "eps",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

word porousModel(porousProperties.lookupOrDefault<word>("porousModel", "none"));

if (porousModel != "vanGenuchten" && porousModel != "brooksCorey" 
    && porousModel != "none")
{
    FatalErrorInFunction
        << "Unknown porous model: " << porousModel << nl
        << "Valid options are: vanGenuchten, brooksCorey, none" << nl
        << exit(FatalError);
}

Info<< "Selected porous model: " << porousModel << nl << endl;

// Handle case when no porous model is specified
if (porousModel == "none")
{
    Info<< "No porous model specified - setting porosity to unity\n" << endl;
    forAll(eps, celli)
    {
        eps[celli] = 1.0;
    }
}

// VAN GENUCHTEN MODEL COEFFICIENTS
dictionary coefficients(porousProperties.subDict("coefficients"));

// Residual saturation [-]
dimensionedScalar Sr
(
    "Sr", 
    dimensionSet(0, 0, 0, 0, 0, 0, 0), 
    coefficients.lookupOrDefault("Sr", 0.0)
);

// Maximum saturation [-]
dimensionedScalar SeMax
(
    "SeMax", 
    dimensionSet(0, 0, 0, 0, 0, 0, 0), 
    coefficients.lookupOrDefault("SeMax", 0.999)
);

// Minimum effective saturation for numerical stability [-]
dimensionedScalar SeMin
(
    "SeMin",
    dimensionSet(0, 0, 0, 0, 0, 0, 0),
    coefficients.lookupOrDefault("SeMin", 1e-6)
);

// Upper limit of the water saturation in the capillary curves [-]: pc and
// dpcdSw are evaluated in Swc = Sw limited to [Sr, SwCap]; Kr is evaluated in Se
dimensionedScalar SwCap
(
    "SwCap",
    dimensionSet(0, 0, 0, 0, 0, 0, 0),
    coefficients.lookupOrDefault("SwCap", 0.99)
);
if (SwCap.value() <= Sr.value() || SwCap.value() >= 1.0)
{
    FatalErrorInFunction
        << "SwCap " << SwCap.value() << " must lie between Sr " << Sr.value()
        << " and 1" << nl
        << exit(FatalError);
}
Info<< "pc and dpcdSw from Sw limited to [" << Sr.value() << ", "
    << SwCap.value() << "], Kr from Se" << nl << endl;

// Van Genuchten parameter n for imbibition [-]
dimensionedScalar nIm
(    
    "nIm",
    dimensionSet(0, 0, 0, 0, 0, 0, 0), 
    coefficients.lookupOrDefault("nIm", 2.0)
);

// Pore connectivity parameter for imbibition [-]
dimensionedScalar lIm
(    
    "lIm",
    dimensionSet(0, 0, 0, 0, 0, 0, 0), 
    coefficients.lookupOrDefault("lIm", 0.5)
);

// Air-entry pressure for imbibition [Pa]
volScalarField pc0Im
(   
    IOobject
    (   
        "pc0Im",
        runTime.timeName(),
        mesh
    ),
    mesh,
    dimensionedScalar
    (
        "pc0Im",
        dimensionSet(1, -1, -2, 0, 0, 0, 0),
        coefficients.lookupOrDefault("pc0Im", 1000.0)
    )
);

// Van Genuchten parameter n for drainage [-]
dimensionedScalar nDr
(    
    "nDr",
    dimensionSet(0, 0, 0, 0, 0, 0, 0), 
    coefficients.lookupOrDefault("nDr", 2.0)
);

// Pore connectivity parameter for drainage [-]
dimensionedScalar lDr
(    
    "lDr",
    dimensionSet(0, 0, 0, 0, 0, 0, 0), 
    coefficients.lookupOrDefault("lDr", 0.5)
);

// Air-entry pressure for drainage [Pa]
volScalarField pc0Dr
(   
    IOobject
    (   
        "pc0Dr",
        runTime.timeName(),
        mesh
    ),
    mesh,
    dimensionedScalar
    (
        "pc0Dr",
        dimensionSet(1, -1, -2, 0, 0, 0, 0),
        coefficients.lookupOrDefault("pc0Dr", 1000.0)
    )
);

dimensionedScalar mIm = 1.0 - 1.0/nIm;
dimensionedScalar mDr = 1.0 - 1.0/nDr;

// BROOKS-COREY MODEL COEFFICIENTS
// Brooks-Corey parameter lambda for imbibition [-]
dimensionedScalar lambdaIm
(    
    "lambdaIm",
    dimensionSet(0, 0, 0, 0, 0, 0, 0), 
    coefficients.lookupOrDefault("lambdaIm", 2.0)
);
// Air-entry pressure for imbibition [Pa]
volScalarField pcdIm
(   
    IOobject
    (   
        "pcdIm",
        runTime.timeName(),
        mesh
    ),
    mesh,
    dimensionedScalar
    (
        "pcdIm",
        dimensionSet(1, -1, -2, 0, 0, 0, 0),
        coefficients.lookupOrDefault("pcdIm", 1000.0)
    )
);

// Brooks-Corey parameter lambda for drainage [-]
dimensionedScalar lambdaDr
(    
    "lambdaDr",
    dimensionSet(0, 0, 0, 0, 0, 0, 0), 
    coefficients.lookupOrDefault("lambdaDr", 2.0)
);
// Air-entry pressure for drainage [Pa]
volScalarField pcdDr
(   
    IOobject
    (   
        "pcdDr",
        runTime.timeName(),
        mesh
    ),
    mesh,
    dimensionedScalar
    (
        "pcdDr",
        dimensionSet(1, -1, -2, 0, 0, 0, 0),
        coefficients.lookupOrDefault("pcdDr", 1000.0)
    )
);

dimensionedScalar etaIm = (2.0 + 3.0*lambdaIm)/lambdaIm; 
dimensionedScalar etaDr = (2.0 + 3.0*lambdaDr)/lambdaDr; 

// NUMERICAL LIMITERS
dictionary limiters(porousProperties.subDict("limiters"));

// Maximum allowed dpcdSw [Pa] (most negative value)
dimensionedScalar dpcdSwMax
(
    "dpcdSwMax", 
    dimensionSet(1, -1, -2, 0, 0, 0, 0), 
    limiters.lookupOrDefault("dpcdSwMax", -1e-2)
);

// Minimum allowed dpcdSw [Pa] (most positive value) 
dimensionedScalar dpcdSwMin
(
    "dpcdSwMin", 
    dimensionSet(1, -1, -2, 0, 0, 0, 0), 
    limiters.lookupOrDefault("dpcdSwMin", -1e+12)
);

// Minimum allowed dpcdSw [Pa] (most positive value) 
dimensionedScalar dpcdSwSmall
(
    "dpcdSwSmall", 
    dimensionSet(1, -1, -2, 0, 0, 0, 0), 
    limiters.lookupOrDefault("dpcdSwSmall", 0.0)
);

// Minimum relative permeability for numerical stability [-]
dimensionedScalar KrSmall
(
    "KrSmall", 
    dimensionSet(0, 0, 0, 0, 0, 0, 0), 
    limiters.lookupOrDefault("KrSmall", 1e-8)
);

/*dimensionedScalar C0
(
    "C0", 
    dimensionSet(0, 0, 0, 0, 0, 0, 0), 
    limiters.lookupOrDefault("C0", 100)
);*/

// HYSTERESIS MODEL
// Regime scalar: 1.0 = imbibition, 0.0 = drainage
// This should be computed based on saturation history
scalar Regime = 1.0;

// Interpolated parameters based on current regime
dimensionedScalar n = Regime * nIm.value() + (1.0 - Regime) * nDr.value();
dimensionedScalar l = Regime * lIm.value() + (1.0 - Regime) * lDr.value();
volScalarField pc0 = Regime * pc0Im + (1.0 - Regime) * pc0Dr;
dimensionedScalar m = Regime * mIm.value() + (1.0 - Regime) * mDr.value();
dimensionedScalar lambda = Regime * lambdaIm.value() + (1.0 - Regime) * lambdaDr.value();
volScalarField pcd = Regime * pcdIm + (1.0 - Regime) * pcdDr;
dimensionedScalar eta = Regime * etaIm.value() + (1.0 - Regime) * etaDr.value();

// ---- per-cell hysteresis (main-branch switching) ----
// Off by default: the solver is then identical to the imbibition-only model.
// When on, a cell that has drained by more than hystSpan below the top of its
// scanning band SwRef (play-type memory, updateHysteresis.H) lies on the main
// drainage curve (pc0Dr, nDr, lDr), with pc blended by w = r (2 - r) in between.
// Kr and dpcdSw stay on the imbibition curve;
// only the branch offset dpcHyst = pc_branch - pc_imbibition is added to the
// capillary flux (SwEqn.H): at equal Sw a drained finger core exerts more
// suction than a wetting neighbour (Glass et al. 1989 persistence mechanism).
const Switch hysteresis
(
    coefficients.lookupOrDefault<Switch>("hysteresis", false)
);
const IOobject::writeOption hystWrite =
    hysteresis ? IOobject::AUTO_WRITE : IOobject::NO_WRITE;

dimensionedScalar hystSpan
(
    "hystSpan", dimless, coefficients.lookupOrDefault("hystSpan", 0.02)
);
// Per-cell regime: 1 = imbibition (wetting), 0 = main drainage
volScalarField hystRegime
(
    IOobject("hystRegime", runTime.timeName(), mesh,
             IOobject::NO_READ, hystWrite),
    mesh, dimensionedScalar("hystRegime", dimless, 1.0)
);
// Top of the scanning band (read on restart). Runs made before 2026-10-22
// wrote SwMax, the historical maximum, instead: if SwRef is missing it starts
// from SwMax, and the first update pulls it down to Sw + hystSpan wherever a
// cell had drained deeper than the band.
volScalarField SwRef
(
    IOobject("SwRef", runTime.timeName(), mesh,
             IOobject::READ_IF_PRESENT, hystWrite),
    Sw
);
if (hysteresis)
{
    IOobject SwRefHeader("SwRef", runTime.timeName(), mesh, IOobject::MUST_READ);
    IOobject SwMaxHeader("SwMax", runTime.timeName(), mesh, IOobject::MUST_READ);
    if
    (
        !SwRefHeader.typeHeaderOk<volScalarField>(true)
     && SwMaxHeader.typeHeaderOk<volScalarField>(true)
    )
    {
        SwRef = volScalarField(SwMaxHeader, mesh);
        Info<< "Hysteresis: no SwRef found, starting from SwMax" << nl << endl;
    }
}
// Branch offset of capillary pressure [Pa]
volScalarField dpcHyst
(
    IOobject("dpcHyst", runTime.timeName(), mesh,
             IOobject::NO_READ, hystWrite),
    mesh, dimensionedScalar("dpcHyst", dimPressure, 0.0)
);
// d(dpcHyst)/dSw from the regime switch [Pa], treated implicitly in SwEqn.H
volScalarField dpcdSwHyst
(
    IOobject("dpcdSwHyst", runTime.timeName(), mesh,
             IOobject::NO_READ, IOobject::NO_WRITE),
    mesh, dimensionedScalar("dpcdSwHyst", dimPressure, 0.0)
);

// Effective saturation [-]
volScalarField Se
(
    IOobject
    (
        "Se",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    (Sw - Sr)/(SeMax - Sr)
);

// Apply numerical limits to effective saturation
Se = max(min(SeMax - SeMin, Se), SeMin);

// Water saturation of the capillary curves (pc, dpcdSw, drainage pc) [-]
volScalarField Swc
(
    IOobject
    (
        "Swc",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    max(min(Sw, SwCap), Sr)
);

// Interpolated saturation at faces
surfaceScalarField Swf("Swf", fvc::interpolate(Sw));

// Relative permeability [-]
Info<< "Creating relative permeability field Kr [-]\n" << endl;
volScalarField Kr
(
    IOobject
    (
        "Kr",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("Kr", dimensionSet(0, 0, 0, 0, 0, 0, 0), 0.0)
);

// Capillary pressure [Pa]
Info<< "Creating capillary pressure field pc [Pa]\n" << endl;
volScalarField pc
(
    IOobject
    (
        "pc",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("pc", dimensionSet(1, -1, -2, 0, 0, 0, 0), 0.0)
);

// Capillary pressure derivative [Pa]
Info<< "Creating dpcdSw field [Pa]\n" << endl;
volScalarField dpcdSw
(
    IOobject
    (
        "dpcdSw",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("dpcdSw", dimensionSet(1, -1, -2, 0, 0, 0, 0), 0.0)
);

// Pore diameter from Kozeny-Carman
//volScalarField dp = sqrt(180.0 * Kabs * sqr(1.0 - eps) / pow(eps, 3.0));

// Representative cell size
//dimensionedScalar dxCell("dxCell", dimLength, 1.0 / gMax(mesh.deltaCoeffs()));
// Inlet Kr
//scalar SeInlet = gAverage(Se.boundaryField()[inletPatchID]);
//dimensionedScalar SeIn("SeIn", dimless, SeInlet);
//dimensionedScalar KrInlet = pow(SeIn, l) * pow(1 - pow(1 - pow(SeIn, 1.0/m), m), 2);

//volScalarField KrSmall("KrSmall", Sr * KrInlet * dxCell / (C0 * dp * SeInlet));

if (porousModel == "vanGenuchten")
{
    Info<< "Initializing van Genuchten model" << nl << endl;

    vanGenuchten vg(m, n, l, pc0);

    Kr = vg.computeKr(Se) + KrSmall;
    pc = vg.computePc(Swc);
    dpcdSw = vg.computedPcdSw(Swc) + dpcdSwSmall;

}
else if (porousModel == "brooksCorey")
{
    Info<< "Initializing Brooks-Corey model" << nl << endl;

    brooksCorey bc(lambda, eta, pcd);

    Kr = bc.computeKr(Se) + KrSmall;
    pc = bc.computePc(Swc);
    dpcdSw = bc.computedPcdSw(Swc) + dpcdSwSmall;

}
else // porousModel == "none"
{
    Info<< "No porous model - using default values" << nl << endl;
}

// Apply numerical limiters
dpcdSw = max(min(dpcdSw, dpcdSwMax), dpcdSwMin);

// Interpolated derivative at faces
surfaceScalarField dpcdSwf("dpcdSwf", fvc::interpolate(dpcdSw));

// Initial hysteresis state
#include "updateHysteresis.H"

// Darcy drag coefficient [kg/(m³·s)]
Info<< "Creating Darcy drag term [kg/(m³·s)]\n" << endl;
volScalarField dragTerm
(
    IOobject
    (
        "dragTerm",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    (eps * Sw * mu) / (Kr * Kabs)
);


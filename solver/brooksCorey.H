/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright held by original author
     \\/     M anipulation  |
\*---------------------------------------------------------------------------*/

#ifndef brooksCorey_H
#define brooksCorey_H

#include "volFields.H"
#include "dimensionedScalar.H"

/*---------------------------------------------------------------------------*\
                       Class brooksCorey Declaration
\*---------------------------------------------------------------------------*/

/*
Description
    Brooks-Corey model for unsaturated porous media relationships.

References:
    Brooks, R.H. and Corey, A.T. (1964). Hydraulic properties of porous media.
    Hydrology Papers, Colorado State University, Fort Collins, Colorado.
*/

class brooksCorey
{
private:

    // Pore size distribution index lambda [-]
    dimensionedScalar lambda_;
    
    // Relative permeability exponent eta [-]
    dimensionedScalar eta_;
    
    // Displacement (air-entry) pressure field pd [Pa]
    volScalarField pcd_;

public:

    brooksCorey
    (
        const dimensionedScalar lambda,
        const dimensionedScalar eta, 
        const volScalarField& pcd
    )
    :
        lambda_(lambda), 
        eta_(eta), 
        pcd_(pcd)
    {}

    // Compute capillary pressure from the saturation of the capillary curves
    // (the solver passes Swc = Sw limited to [Sr, SwCap])
    volScalarField computePc(const volScalarField& S) const
    {
        return pcd_ * pow(S, -1.0/lambda_);
    }

    // Derivative of computePc with respect to its argument, i.e. dpc/dSw
    // when the argument is Swc (2026-10-22: was -(pcd/lambda)/(1 - Sr)
    // Se^(-1/(lambda - 1)), a wrong exponent)
    volScalarField computedPcdSw(const volScalarField& S) const
    {
        return -(pcd_ / lambda_) * pow(S, -1.0/lambda_ - 1.0);
    }
    
    // Compute relative permeability from effective saturation  
    volScalarField computeKr(const volScalarField& Se) const
    {
        return pow(Se, eta_);
    }
};

#endif

// ************************************************************************* //

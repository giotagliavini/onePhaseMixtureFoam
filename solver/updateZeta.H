// Bulk viscosity zeta, selected by zetaModel in thermophysicalProperties
// (mixture/transport), with the coefficients zetaCoeff, alpha, beta:
//
//   constant      zeta = zetaCoeff
//   exponential   zeta = zetaCoeff*(1 + alpha*exp(0.5*alpha*Se/max(1 - Se, Sr)))
//   dpcdSw        zeta = zetaCoeff*(1 + alpha*(pc0Im/mag(dpcdSw))^beta)
//   oneMinusSw    zeta = zetaCoeff*max(1 - Sw, SeMin)^alpha
//
// Se and dpcdSw are the current limited fields (createPorousFields.H,
// updatePorousFields.H). Same laws as the 1D twin (model1d.zeta_of: 'exp',
// 'pcratio', 'pow1mSw').
if (zetaModel == "exponential")
{
    zeta = zetaCoeff*(1.0 + alpha*exp(0.5*alpha*Se/max(1.0 - Se, Sr)));
}
else if (zetaModel == "dpcdSw")
{
    zeta = zetaCoeff*(1.0 + alpha*pow(pc0Im/mag(dpcdSw), beta));
}
else if (zetaModel == "oneMinusSw")
{
    zeta = zetaCoeff*pow(max(1.0 - Sw, SeMin), alpha);
}
else
{
    zeta = zetaCoeff;
}

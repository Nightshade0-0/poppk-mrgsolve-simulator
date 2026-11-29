$PROB
//2-Compartment Oral Population PK Model with Weight & Renal Covariates

$PARAM @annotated
TVCL   : 12.0  : Typical clearance (L/h) at WT=70kg, eGFR=90 mL/min
TVV2   : 65.0  : Typical central volume (L) at WT=70kg
TVQ    : 4.5   : Typical intercompartmental clearance (L/h)
  TVV3   : 110.0 : Typical peripheral volume (L)
  TVKA   : 1.4   : Typical absorption rate constant (1/h)
  WT_CL  : 0.75  : Allometric exponent on CL and Q
WT_V   : 1.00  : Allometric exponent on V2 and V3
GFR_CL : 0.60  : Power exponent of eGFR on CL
WT     : 70.0  : Individual body weight (kg)
  EGFR   : 90.0  : Individual eGFR (mL/min/1.73m2)
  
  $CMT @annotated
GUT    : Extravascular depot compartment (mg)
  CENT   : Central plasma compartment (mg)
  PERIPH : Peripheral tissue compartment (mg)
  
  $OMEGA @annotated @block
ECL : 0.09               : IIV on CL (~30% CV)
  EV2 : 0.03 0.0625        : IIV on V2 (~25% CV, correlated with CL)
  EKA : 0.00 0.00   0.16   : IIV on KA (~40% CV)
  
  $SIGMA @annotated
PROP : 0.0225 : Proportional residual error variance (15% CV)
  ADD  : 0.01   : Additive residual error variance (0.1 mg/L SD)
  
  $MAIN
double CL = TVCL * pow(WT / 70.0, WT_CL) * pow(EGFR / 90.0, GFR_CL) * exp(ECL);
double V2 = TVV2 * pow(WT / 70.0, WT_V) * exp(EV2);
double Q  = TVQ  * pow(WT / 70.0, WT_CL);
double V3 = TVV3 * pow(WT / 70.0, WT_V);
double KA = TVKA * exp(EKA);

double K20 = CL / V2;
double K23 = Q  / V2;
double K32 = Q  / V3;

$ODE
dxdt_GUT    = -KA * GUT;
dxdt_CENT   =  KA * GUT - (K20 + K23) * CENT + K32 * PERIPH;
dxdt_PERIPH =  K23 * CENT - K32 * PERIPH;

$TABLE
double IPRED = CENT / V2;
double DV    = IPRED * (1.0 + PROP) + ADD;
if (DV < 0.0) {
  DV = 0.0;
}

$CAPTURE IPRED DV CL V2 KA WT EGFR
/*****************************************************************************
* Project: RooFit                                                           *
*                                                                           *
*                       *
*****************************************************************************/
 // Your description goes here...


 #include "Riostream.h"
 #include "dGoverdctPSigPdf.h"
 #include "RooAbsReal.h"
 #include "RooAbsCategory.h"
 #include <math.h>
 #include "TMath.h"
 ClassImp(dGoverdctPSigPdf)
 dGoverdctPSigPdf::dGoverdctPSigPdf(const char *name, const char *title,
                        RooAbsReal& _ctP,
                        RooAbsReal& _alphaG,
                        RooAbsReal& _l1P,
                        RooAbsReal& _l2P,
                        RooAbsReal& _l3P,
		                RooAbsReal& _l4P)  :
   RooAbsPdf(name,title),
   ctP("ctP","ctP",this,_ctP),
   alphaG("alphaG","alphaG",this,_alphaG),
   l1P("l1P","l1P",this,_l1P),
   l2P("l2P","l2P",this,_l2P),
   l3P("l3P","l3P",this,_l3P),
   l4P("l4P","l4P",this,_l4P)
 {
 }
 dGoverdctPSigPdf::dGoverdctPSigPdf(const dGoverdctPSigPdf& other, const char* name) :
   RooAbsPdf(other,name),
   ctP("ctP",this,other.ctP),
   alphaG("alphaG",this,other.alphaG),
   l1P("l1P",this,other.l1P),
   l2P("l2P",this,other.l2P),
   l3P("l3P",this,other.l3P),
   l4P("l4P",this,other.l4P)
 {
 }
 Double_t dGoverdctPSigPdf::evaluate() const
 {
   // ENTER EXPRESSION IN TERMS OF VARIABLE ARGUMENTS HERE
   // ENTER EXPRESSION IN TERMS OF VARIABLE ARGUMENTS HERE
   Double_t effctP = 1.;

   // Efficacite en cosThetaP : Legendre polynomial of order 4  (parameters are transformed in normal polynomials to simplify the integrals)
   Double_t c0P, c1P, c2P, c3P, c4P;
   Double_t lNormL = (1. -0.5*l2P + 3./8.*l4P);
   c0P = 1.;
   c1P = l1P/lNormL;
   c2P = (l2P*3./2.-l4P*30./8.)/lNormL;
   c3P = (l3P*5./2.)/lNormL;
   c4P = (l4P*35./8.)/lNormL;

   effctP = c0P + c1P*ctP + c2P*ctP*ctP + c3P*ctP*ctP*ctP + c4P*ctP*ctP*ctP*ctP ;
   Double_t alphaL = 0.754 ; 
   Double_t theVal = 1. - alphaG * alphaL *ctP ;
   theVal = theVal*effctP ;

   
   return theVal ;
 }
 Int_t dGoverdctPSigPdf::getAnalyticalIntegral(RooArgSet& allVars, RooArgSet& analVars, const char* /*rangeName*/) const  
 { 
   // LIST HERE OVER WHICH VARIABLES ANALYTICAL INTEGRATION IS SUPPORTED, 
   // ASSIGN A NUMERIC CODE FOR EACH SUPPORTED (SET OF) PARAMETERS 
   // THE EXAMPLE BELOW ASSIGNS CODE 1 TO INTEGRATION OVER VARIABLE X
   // YOU CAN ALSO IMPLEMENT MORE THAN ONE ANALYTICAL INTEGRAL BY REPEATING THE matchArgs 
   // EXPRESSION MULTIPLE TIMES
   if (matchArgs(allVars,analVars,ctP)) return 1 ; 
   return 0 ; 
 } 
 Double_t dGoverdctPSigPdf::analyticalIntegral(Int_t code, const char* rangeName) const
 {
   // RETURN ANALYTICAL INTEGRAL DEFINED BY RETURN CODE ASSIGNED BY getAnalyticalIntegral
   // THE MEMBER FUNCTION x.min(rangeName) AND x.max(rangeName) WILL RETURN THE INTEGRATION
   // BOUNDARIES FOR EACH OBSERVABLE x


   ///////////////////// CODE FOR EFFICIENCY WITH LEGENDRE ////////////////////////////
   // Efficacite en cosThetaP : Legendre polynomial of order 4 defined between -1 and 1 (parameters are transformed in normal polynomials to simplify the integrals)
   Double_t c0P, c1P, c2P, c3P, c4P;
   Double_t lNormL = (1. -0.5*l2P + 3./8.*l4P);
   c0P = 1.;
   c1P = l1P/lNormL;
   c2P = (l2P*3./2.-l4P*30./8.)/lNormL;
   c3P = (l3P*5./2.)/lNormL;
   c4P = (l4P*35./8.)/lNormL;

   Double_t effctP = c0P + c1P*ctP + c2P*ctP*ctP + c4P*ctP*ctP*ctP*ctP ;


   Double_t theVal ;

   Double_t Int_effctP ; //  int_{ctPMin,ctPMax} effctP
   Double_t Int_ctP_effctP ; //  int_{ctPMin,ctPMax} ctP * effctP
   
   Double_t ctPMin = ctP.min(rangeName) ;
   Double_t ctPMax = ctP.max(rangeName) ;


   //------------------------------------------------------------------------------
   // Now compute the integrals for ctP
   Double_t delta_ctP = ctPMax- ctPMin ;
   Double_t delta_ctP2 = 0. ;
   Double_t delta_ctP3 = pow(ctPMax,3)-pow(ctPMin,3) ;
   Double_t delta_ctP4 = 0. ;
   Double_t delta_ctP5 = pow(ctPMax,5)-pow(ctPMin,5) ;
   Double_t delta_ctP6 = 0. ;
   Double_t delta_ctP7 = pow(ctPMax,7)-pow(ctPMin,7) ;
   if (ctPMin != -ctPMax) {
     delta_ctP2 = pow(ctPMax,2)-pow(ctPMin,2) ;
     delta_ctP4 = pow(ctPMax,4)-pow(ctPMin,4) ;
     delta_ctP6 = pow(ctPMax,6)-pow(ctPMin,6) ;
   }
// integrals for ctP
   Int_effctP = c0P*delta_ctP + (c1P/2.)*delta_ctP2 + (c2P/3.)*delta_ctP3  + (c3P/4.)*delta_ctP4 + (c4P/5.)*delta_ctP5 ;
   Int_ctP_effctP = (c0P/2.)*delta_ctP2 + (c1P/3.)*delta_ctP3 + (c2P/4.)*delta_ctP4 + (c3P/5.)*delta_ctP5 + (c4P/6.)*delta_ctP6 ;
   Double_t alphaL = 0.754 ; 
   // end of all the intermediate formulae !
   //---------------------------------------------------------------------------
   switch (code) {
   case 1 :
     theVal = Int_effctP  - alphaG * alphaL * Int_ctP_effctP;     
     return theVal  ;
   default :
     return 0 ;
   }
 }

#include <iostream>
#include <fstream>
#include <sstream>
#include <iomanip>
#include <stdio.h>

#include <TMath.h>
#include <RooBinning.h>
#include <Roo1DTable.h>
#include <RooAbsReal.h>
#include <RooAddModel.h>
#include <RooAddPdf.h>
#include <RooArgSet.h>
#include <RooBDecay.h>
#include <RooCategory.h>
#include <RooCmdArg.h>
#include <RooConstVar.h>
#include <RooDataSet.h>
#include <RooDataHist.h>
#include <RooDecay.h>
#include <RooEffProd.h>
#include <RooExponential.h>
#include <RooExtendPdf.h>
#include <RooFit.h>
#include <RooFitResult.h>
#include <RooGaussian.h>
#include <RooCBShape.h>
#include <RooGaussModel.h>
#include <RooGenericPdf.h>
#include <RooGlobalFunc.h>
#include <RooHistPdf.h>
#include <RooKeysPdf.h>
#include <RooMCStudy.h>
#include <RooPlot.h>
#include <RooPolynomial.h>
#include <RooExponential.h>
#include <RooProdPdf.h>
#include <RooRealVar.h>
#include <RooResolutionModel.h>
#include <RooRandom.h>
#include <RooSuperCategory.h>
#include <RooRealConstant.h>
#include <RooSimultaneous.h>
#include <RooTruthModel.h>
#include <RooWorkspace.h>
#include <RooSimWSTool.h>
#include <TROOT.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TFile.h>
#include <TH2.h>
#include <TTree.h>
#include <TLegend.h>
#include <TString.h>
#include <TPaveText.h>
#include "TStyle.h"
#include "TInterpreter.h"
#include "dGoverdctPSigPdf.h"
//#include "ToyNtuple.h"  
using namespace std;
using namespace RooFit;


//

//------------------------------------------------------------------------
void fillTheDataSetToys(Double_t nData, RooWorkspace& wToFit,RooWorkspace& wToGenerate,TString generalFileName) {
  RooRealVar* mB = wToFit.var("mB");
  RooRealVar* ctP = wToFit.var("ctP") ; 
  

  // toys generation  ! 
  RooAbsPdf* Lb2LGammaPdfToGenerate = wToGenerate.pdf("Lb2LGammaPdfToGenerate") ; 
  
  cout<<"Generating n= "<<nData <<endl ; 
  RooDataSet* dataSetFinal = Lb2LGammaPdfToGenerate->generate(RooArgSet(*mB,*ctP), nData) ; 
  TString dataSetName = generalFileName+".txt";
  dataSetFinal->write(dataSetName);

}
//------------------------------------------------------------------------
void createAndStorePdf(  RooWorkspace & wToGenerate, RooWorkspace & wToFit) {
  //observables

  //Read variables : observables
  RooRealVar* mB = new RooRealVar("mB", "m(L Gamma)", 4700., 6500., "MeV/c^{2}");
  RooRealVar ctP("ctP","ctP",-1.,1.) ; 

  // --------------------------------------------------------------------------------
  // --------------------------------------------------------------------------------
  // Creation PDF de masse ! 
  // --------------------------------------------------------------------------------
  // Signal 
  RooRealVar* sigmaCB = new RooRealVar("sigmaCB","Signal CB mass resolution"  , 42, 2.,200.,"MeV/c^{2}");
  RooRealVar* massBCB = new RooRealVar("massBCB","B mass",5279.,4500.,6500.,"MeV/c^{2}" );
  RooRealVar *alphaLCB = new RooRealVar("alphaLCB", "alphaLCB", 0.34,  0.1,  10.0  );
  RooRealVar *alphaRCB = new RooRealVar("alphaRCB", "alphaRCB", 0.34,  0.1,  10.0  );
  RooRealVar *nL   = new RooRealVar("nL",   "nL",   100,  0.1,  100.0  );
  RooRealVar *nR   = new RooRealVar("nR",   "nR",   100,  0.1,  100.0  );

  RooCrystalBall MSigPdf("MSigPdf", "Double-sided Crystal Ball",
                       *mB, *massBCB, *sigmaCB,
                       *alphaLCB, *nL,
                       *alphaRCB, *nR);

  // Combinatorial background  
  RooRealVar *CombSlopenCombBkg= new RooRealVar("CombSlopenCombBkg","CombSlopenCombBkg",-0.0050,-.1,.0);  
  RooAbsPdf  *MCombPdf = new RooExponential("MCombPdf","MCombPdf",*mB,*CombSlopenCombBkg);


  // --------------------------------------------------------------------------------
  // --------------------------------------------------------------------------------
  // Creation PDF angulaire ! 
  // --------------------------------------------------------------------------------
  // Signal PDF ; Needs angular efficiency 
  // parameters for the angular efficiencies
  // These parameters are Legendre Polynomials coefficients ... Warning works only for ctL between -0.8 and +0.8 
  RooRealVar c4P("c4P","c4P",0.,-100.,100.) ;
  RooRealVar c3P("c3P","c3P",0.,-100.,100.) ;
  RooRealVar c2P("c2P","c2P",0.,-100.,100.) ;
  RooRealVar c1P("c1P","c1P",0.,-100.,100.) ;

  RooArgSet* efficiencyParameters = new RooArgSet() ; 
  efficiencyParameters->add(c1P) ; 
  efficiencyParameters->add(c2P) ; 
  efficiencyParameters->add(c3P) ; 
  efficiencyParameters->add(c4P) ; 
  // Fit parameters for the signal angular PDF 
  RooRealVar alphaG("alphaG","alphaG",-2.,0.,2.) ;
  
  // Angular signal PDF 

  dGoverdctPSigPdf dGSigPdf("dGSigPdf","dGSigPdf",ctP,alphaG,c1P,c2P,c3P,c4P) ; 

  // --------------------------------------------------------------------------------
  // Combinatorial backkground PDF 
  // - - - - - - - - - 
  //ctP
  RooRealVar* aP1 = new RooRealVar("aP1","",0.,-100.,100.);
  RooRealVar* aP2 = new RooRealVar("aP2","",0,-100.,100.);
  RooRealVar* aP3 = new RooRealVar("aP3","",0,-100.,100.);
  RooRealVar* aP4 = new RooRealVar("aP4","",0,-100.,100.);
  RooPolynomial *angularCombPdf = new RooPolynomial("angularCombPdf","cosThetaP background distribution",ctP,RooArgList(*aP1,*aP2,*aP3,*aP4));
  // --------------------------------------------------------------------------------
  // General PDF 
  // Overall Signal PDF : 
  RooProdPdf sigPdf("sigPdf"," signal PDF (mass*angles)",RooArgList(MSigPdf,dGSigPdf));
  // Combinatorial 
  RooProdPdf combPdf("combPdf"," Combinatorial PDF (mass*angles)",RooArgList(*MCombPdf,*angularCombPdf)); 
  

  RooRealVar* fSig = new RooRealVar("fSig","fSig",.6,0.,1.);


  //////////////////// Full  Pdf
  //Master PDF
  // for generation 
  RooAddPdf *Lb2LGammaPdfToGenerate = new RooAddPdf("Lb2LGammaPdfToGenerate","Lb2LGamma pdf ToGenerate",RooArgList(sigPdf,combPdf),*fSig);
  // for fit 
  RooAddPdf *Lb2LGammaPdfToFit = new RooAddPdf("Lb2LGammaPdfToFit","Lb2LGamma pdf ",RooArgList(sigPdf,combPdf),*fSig);

  // fill with the proper intial values for fit 
    // Make dummy data set for use by simpdf builder later on

  std::unique_ptr<RooArgSet> allParamsToFit{Lb2LGammaPdfToFit->getParameters(ctP)};


    // Print all parameters
    std::cout << "Parameters of the PDF:" << std::endl;
    allParamsToFit->Print();
    allParamsToFit->readFromFile("Lb2LG.input","READ","Initial parameter values") ;
    allParamsToFit->writeToFile("Lb2LG_allParamsToFit.txt");
    allParamsToFit->Print() ; 
   
    wToFit.import(*Lb2LGammaPdfToFit);
    // fill with the proper intial values for toy generation

  std::unique_ptr<RooArgSet> allParamsToGenerate{Lb2LGammaPdfToGenerate->getParameters(ctP)};

  allParamsToGenerate->readFromFile("Lb2LG_ForGeneration.input","READ","Initial parameter values") ;
  allParamsToGenerate->writeToFile("Lb2LG_allParamsToGenerate.txt");

  wToGenerate.import(*Lb2LGammaPdfToGenerate);

  cout<<" workspace ToGenerate : "<<endl ;
  wToGenerate.Print();
  cout<<"workspace ToFit  : "<<endl ;
  wToFit.Print();
  RooRealVar* ttBete =wToFit.var("CombSlopenCombBkg");
 cout<<"ttBeta = "<<endl; 
  ttBete->Print() ;  



} 


//---------------------------------------------------------------------------------
void plotTheFitPaper(Double_t nData, RooWorkspace& wToFit, TString generalFileName) {
   cout<<"On est ds plot the fit paper"<<endl ;
   gROOT->ProcessLine(".x lhcbstyle.C");
  TString fileToFit = generalFileName+".txt";
  RooRealVar* mB = wToFit.var("mB");
  RooRealVar* ctP = wToFit.var("ctP") ; 
  RooRealVar* fSig = wToFit.var("fSig") ; 

  
  RooAbsPdf* Lb2LGammaPdfToFit  = wToFit.pdf("Lb2LGammaPdfToFit") ; 

  RooDataSet* dataSetFinal = RooDataSet::read(fileToFit,RooArgList(*mB, *ctP));
  TPaveText *lhcbName = new TPaveText(0.8,0.88,0.85,0.93,"BRNDC");
  lhcbName->SetFillColor(0);
  lhcbName->SetTextAlign(12);
  lhcbName->SetBorderSize(0);
  lhcbName->SetTextSize(0.07);
  lhcbName->AddText("LHCb");  

  RooPlot* mBPlot = mB->frame(40);
  mBPlot->SetTitle("") ;   
  


  RooPlot* ctPPlot = ctP->frame(20);
  ctPPlot->SetTitle("") ;   
  

  TCanvas* cdata_mB = new TCanvas("cdata_mB","L gamma data",800,550); 
  cdata_mB->cd(1) ; 
  dataSetFinal->plotOn(mBPlot,Name("myData_mB")) ; 
  Lb2LGammaPdfToFit->plotOn(mBPlot,Name("Pdf_mB")) ; 

 Lb2LGammaPdfToFit->plotOn(mBPlot,RooFit::Components("combPdf"),RooFit::LineStyle(kDashed), RooFit::LineColor(kBlack));
 Lb2LGammaPdfToFit->plotOn(mBPlot,RooFit::Components("sigPdf"),RooFit::LineStyle(kDashed), RooFit::LineColor(kRed));



  lhcbName->Draw() ; 


  TLegend *leg_mB = new TLegend(0.2,0.85,0.5,0.93 );
  leg_mB->SetBorderSize(0);
  leg_mB->SetFillColor(0);
  leg_mB->SetTextSize(0.05);
  

  mBPlot->addObject(leg_mB);
  mBPlot->Draw(); 
  cdata_mB->SaveAs("Lb2LG_mB.pdf");
  
  TCanvas* cdata_ctP = new TCanvas("cdata_ctP","Lb2LG ctP data",800,550); 
  cdata_ctP->cd(1) ; 
  dataSetFinal->plotOn(ctPPlot,Name("myData_ctP")) ; 
  Lb2LGammaPdfToFit->plotOn(ctPPlot,Name("Pdf_ctP")) ; 
  Lb2LGammaPdfToFit->plotOn(ctPPlot,RooFit::Components("combPdf"),RooFit::LineStyle(kDashed), RooFit::LineColor(kBlack));
  Lb2LGammaPdfToFit->plotOn(ctPPlot,RooFit::Components("sigPdf"),RooFit::LineStyle(kDashed), RooFit::LineColor(kRed));



  ctPPlot->Draw(); 
  lhcbName->Draw() ; 
  cdata_ctP->SaveAs("Lb2LG_ctP.pdf");


  cout<<"--------------------------------------------------------------------"<<endl ; 
  cout<<"Computed signal yield "<<fSig->getVal()*nData <<" +/- "<<fSig->getError()*nData<<endl ; 

  Double_t mBmin = 5387.; 
  Double_t mBmax = 5852.; 

   mB->setRange("sigRegion", mBmin, mBmax) ; 


  RooPlot* ctPPlotSig = ctP->frame(20);
  ctPPlotSig->SetTitle("Signal region") ;   
  TCanvas* cdata_ctP2 = new TCanvas("cdata_ctP2","Lb2LG ctP data",800,550); 
  cdata_ctP2->cd(1) ; 
  dataSetFinal->plotOn(ctPPlotSig,CutRange("sigRegion"));
  Lb2LGammaPdfToFit->plotOn(ctPPlotSig,ProjectionRange("sigRegion"));
  Lb2LGammaPdfToFit->plotOn(ctPPlotSig,ProjectionRange("sigRegion"),RooFit::Components("combPdf"),RooFit::LineStyle(kDashed), RooFit::LineColor(kBlack));
  Lb2LGammaPdfToFit->plotOn(ctPPlotSig,ProjectionRange("sigRegion"),RooFit::Components("sigPdf"),RooFit::LineStyle(kDashed), RooFit::LineColor(kRed));
  ctPPlotSig->Draw(); 
  cdata_ctP2->SaveAs("Lb2LG_ctP_signalregion.pdf");


}
//...........................................................................................................

void fit(RooWorkspace& wToFit, TString generalFileName , TString outputLevel , Double_t& fitStatus) {
  RooRealVar* mB = wToFit.var("mB");
  RooRealVar* ctP = wToFit.var("ctP") ; 

  RooAbsPdf* Lb2LGammaPdfToFit = wToFit.pdf("Lb2LGammaPdfToFit") ; 

  TString fileToFit = generalFileName+".txt";

  RooDataSet* dataSetFinal = RooDataSet::read(fileToFit,RooArgList(*mB, *ctP));
 
  // reset the parameters to standard values ! 
  RooRealVar* alphaG = wToFit.var("alphaG") ; 
  RooRealVar* fSig = wToFit.var("fSig") ; 
  RooRealVar* CombSlopenCombBkg = wToFit.var("CombSlopenCombBkg") ; 

  RooArgSet* parametersTofit = new RooArgSet() ; 
  parametersTofit->add(*alphaG) ; 
  parametersTofit->add(*fSig) ; 
  parametersTofit->add(*CombSlopenCombBkg) ; 

  TString theInputFileName = "Lb2LG.input" ; 
  parametersTofit->readFromFile(theInputFileName,"READ","Initial parameter values") ;

  parametersTofit->Print() ; 
   wToFit.Print() ;  
  //std::unique_ptr<RooFitResult> r{Lb2LGammaPdfToFit->fitTo(*dataSetFinal,Minos(kTRUE),Save(kTRUE),Strategy(2),PrintLevel(1))} ;
  if (outputLevel == "Bavard")  {

    //alphaG->setVal(0.) ; 
    //alphaG->setConstant(kTRUE) ; 
    std::unique_ptr<RooFitResult> res_fit{Lb2LGammaPdfToFit->fitTo(*dataSetFinal,Minos(kFALSE),Save(kTRUE),PrintLevel(1))} ;
    res_fit->Print("v");
    //alphaG->setConstant(kFALSE) ; 
    //fSig->setConstant(kTRUE) ; 
    //CombSlopenCombBkg->setConstant(kTRUE) ; 
    //std::unique_ptr<RooFitResult> res_fit2{Lb2LGammaPdfToFit->fitTo(*dataSetFinal,Minos(kFALSE),Save(kTRUE),PrintLevel(1))} ;
    //res_fit2->Print("v");



    fitStatus = res_fit->status() ; 
    

    cout<<"******************************************************************************************************"<<endl;
    cout<<" Fitted alphaG = "<<alphaG->getVal()<<" +/- "<<alphaG->getError()<<endl;
    cout<<" Fitted fSig = "<<fSig->getVal()<<" +/- "<<fSig->getError()<<endl;
    cout<<" Fitted CombSlopenCombBkg = "<<CombSlopenCombBkg->getVal()<<" +/- "<<CombSlopenCombBkg->getError()<<endl;
    cout<<"******************************************************************************************************"<<endl;
   // cout<<" alors fitRes->status() = "<<fitStatus<<endl ; 

}else{
      std::unique_ptr<RooFitResult> res_fit{Lb2LGammaPdfToFit->fitTo(*dataSetFinal,Minos(kFALSE),Save(kTRUE),PrintLevel(-1))} ;
      fitStatus = res_fit->status() ; 

    }
}
//------------------------------------------------------------------------
void Lb2LGamma() {


  gROOT->ProcessLine(".x lhcbstyle.C");
  // Workspaces one for generation of toys , one for the fit ...
  
  RooWorkspace wToGenerate("wToGenerate","wToGenerate") ;
  RooWorkspace wToFit("wToFit","wToFit") ;

  RooRandom::randomGenerator()->SetSeed(1900) ;
  createAndStorePdf(wToGenerate,wToFit);

  Double_t fitStatus = -1789;
  //Double_t nData = 10000000.;
  //Double_t nData = 1400000.;
  //Double_t nData = 3500000.;
  //Double_t nData = 4666666. ;
  Double_t nData = 2000000. ;
  TString generalFileName  =  "Toys_Results"; 

  Int_t nToys = 1;

  const Int_t nVarToCheck= 3 ;
      
  TString allVarName[nVarToCheck] ;
  allVarName[0] = "fSig";
  allVarName[1] = "alphaG";
  allVarName[2] = "CombSlopenCombBkg";

  TString genVarName[nVarToCheck] ; 
  TString fitVarName[nVarToCheck] ; 
  TString errVarName[nVarToCheck] ; 
  TString pullVarName[nVarToCheck] ; 
      
  Double_t genValue[nVarToCheck] ; 
  Double_t fitValue[nVarToCheck] ; 
  Double_t errValue[nVarToCheck] ; 
  Double_t pullValue[nVarToCheck] ;
      
  TTree* treeToys = new TTree("treeToys","Tree containing the toy results");
  for (Int_t ivar = 0; ivar < nVarToCheck ; ivar++){ 
        TString theVarName =  allVarName[ivar]; 
        genVarName[ivar] = theVarName+"_Gen" ; 
        fitVarName[ivar] = theVarName+"_Fit" ; 
        errVarName[ivar] = theVarName+"_Err" ; 
        pullVarName[ivar] = theVarName+"_Pull" ; 
        treeToys->Branch(fitVarName[ivar],&fitValue[ivar]);
        treeToys->Branch(genVarName[ivar],&genValue[ivar]);
        treeToys->Branch(errVarName[ivar],&errValue[ivar]);
        treeToys->Branch(pullVarName[ivar],&pullValue[ivar]);
  }
    
    fstream toysFile;
    TString outFileName = generalFileName+".output" ;
    toysFile.open(outFileName, fstream::out);


    for ( Int_t i = 0 ; i < nToys ; i++ ) {
      RooRealVar* fSigGen = wToGenerate.var("fSig") ; 
      RooRealVar* alphaGGen = wToGenerate.var("alphaG") ; 
      RooRealVar* CombSlopenCombBkgGen = wToGenerate.var("CombSlopenCombBkg") ; 

      toysFile<<"Toy "<<i<<" Generated fSig = "<<fSigGen->getVal()<<endl;
      toysFile<<"Toy "<<i<<" Generated alphaG = "<<alphaGGen->getVal()<<endl;
      toysFile<<"Toy "<<i<<" Generated CombSlopenCombBkgGen = "<<CombSlopenCombBkgGen->getVal()<<endl;

      fillTheDataSetToys(nData, wToFit,wToGenerate,generalFileName);
      if (i == 0) fit(wToFit,generalFileName,"Bavard",fitStatus) ; 
      if (i  > 0) fit(wToFit,generalFileName,"Silent",fitStatus) ; 

      RooRealVar* fSig = wToFit.var("fSig") ; 
      RooRealVar* alphaG = wToFit.var("alphaG") ; 
      RooRealVar* CombSlopenCombBkg = wToFit.var("CombSlopenCombBkg") ; 

      toysFile<<"Toy "<<i<<" Fitted fSig = "<<fSig->getVal() <<" +/- "<<fSig->getError()<<endl;
      toysFile<<"Toy "<<i<<" Fitted alphaG = "<<alphaG->getVal() <<" +/- "<<alphaG->getError()<<endl;
      toysFile<<"Toy "<<i<<" Fitted CombSlopenCombBkg = "<<CombSlopenCombBkg->getVal() <<" +/- "<<CombSlopenCombBkg->getError()<<endl;
      toysFile<<"Toy "<<i<<" fitstatus " <<fitStatus<<endl ; 
      if (nToys> 1 ) {
        fitValue[0] = fSig->getVal() ;
        genValue[0] = fSigGen->getVal() ;
        errValue[0] = fSig->getError() ;
        pullValue[0] = (fSig->getVal()-fSigGen->getVal())/fSig->getError();

        fitValue[1] = alphaG->getVal() ;
        genValue[1] = alphaGGen->getVal() ;
        errValue[1] = alphaG->getError() ;
        pullValue[1] = (alphaG->getVal()-alphaGGen->getVal())/alphaG->getError();
        
        fitValue[2] = CombSlopenCombBkgGen->getVal() ;
        genValue[2] = CombSlopenCombBkgGen->getVal() ;
        errValue[2] = CombSlopenCombBkgGen->getError() ;
        pullValue[2] = (CombSlopenCombBkg->getVal()-CombSlopenCombBkgGen->getVal())/CombSlopenCombBkg->getError();
        
        treeToys->Fill();
      }
      if (nToys == 1 ) {
        plotTheFitPaper(nData, wToFit,generalFileName) ;
      }
    }
    if (nToys> 1 ) {
      TString rootFileName = generalFileName+".root" ;

      TFile *fToys = new TFile(rootFileName,"RECREATE") ; 
      treeToys->Write() ;
      fToys->Close() ;    
    }

   




}

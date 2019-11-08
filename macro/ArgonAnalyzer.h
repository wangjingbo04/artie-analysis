/*************************************************************************
    > File Name: ArgonAnalyzer.h
    > Author: Jingbo Wang
    > Mail: jiowang@ucdavis.edu 
    > Created Time: Tue Nov  5 16:57:30 2019
 ************************************************************************/

#ifndef ArgonAnalyzer_h
#define ArgonAnalyzer_h

#include <TROOT.h>
#include <TChain.h>
#include <TH1D.h>
#include <TFile.h>
#include <iostream>
#include <vector>

#ifndef ArtieData_h
#define ArtieData_h
#include "ArtieData.C"
#endif

#ifndef ObjectManager_h
#define ObjectManager_h
#include "ObjectManager.C"
#endif

class ArgonAnalyzer {
public :  
  ArgonAnalyzer(ObjectManager* obj);
  virtual ~ArgonAnalyzer();
  virtual int Cut(Long64_t entry);
  virtual void Initialize();
  virtual void Execute();
  virtual void Finalize();
  void LoadData(TString datatype, ArtieData* data);
  
  double fFlightPath = 63.9; //m
  double fTimeOffset = 0.2617; //us
  ArtieData *fLiquidArgon;
  ArtieData *fGasArgon;
  ObjectManager *fObjManager;
  
  //histograms
  TH1D* fhEneLinearBin_Lar;
  TH1D* fhEneLogBin_Lar;
  TH1D* fhEneLinearBin_Gar;
  TH1D* fhEneLogBin_Gar;
  TH1D* fhTransmission_vs_e;
  TH1D* fhTransmission_vs_e_logbin;
  TH1D* fhXsec_vs_e;
  TH1D* fhXsec_vs_e_logbin;
};

#endif

#ifdef ArgonAnalyzer_cxx

ArgonAnalyzer::ArgonAnalyzer(ObjectManager* obj) {
  fObjManager = obj;
  Initialize();
}

ArgonAnalyzer::~ArgonAnalyzer() {
	
}

int ArgonAnalyzer::Cut(Long64_t entry)
{
// This function may be called from Execute().
// returns  1 if entry is accepted.
// returns -1 otherwise.
   return 1;
}

#endif // #ifdef ArgonAnalyzer_cxx

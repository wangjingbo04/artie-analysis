//////////////////////////////////////////////////////////
// This class has been automatically generated on
// Tue Nov  5 16:39:44 2019 by ROOT version 6.08/00
// from TTree artie/
// found on file: S0Run_20852_500ns_CW_0ns_CBT_0ns_DEBT.root
// This class is modified to read the Artie ROOT file
//////////////////////////////////////////////////////////

#define ArtieData_cxx
#include "ArtieData.h"
#include <TH1.h>
#include <TH2.h>
#include <TStyle.h>
#include <TCanvas.h>

Bool_t ArtieData::AddFile(TString file, Int_t runNo) {
	TFile f(file);
  if(f.IsZombie()) {
  	cout<<"Error: File "<<file<<" not found!"<<endl;
    return 0;
  }
	fChain->Add(file);
	file_RunNumbers.push_back(runNo);
	if(fVerbosity>0) {
    std::cout << " AddFile: " << file << std::endl;  
    std::cout << " Total entries=" << fChain->GetEntries() << std::endl;
  }  
  return 1;
}

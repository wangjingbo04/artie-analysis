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

void ArtieData::Loop()
{
   if (fChain == 0) return;

   Long64_t nentries = fChain->GetEntriesFast();

   Long64_t nbytes = 0, nb = 0;
   for (Long64_t jentry=0; jentry<nentries;jentry++) {
      Long64_t ientry = LoadTree(jentry);
      if (ientry < 0) break;
      nb = fChain->GetEntry(jentry);   nbytes += nb;
      // if (Cut(ientry) < 0) continue;
   }
}

void ArtieData::AddFile(TString file) {
	fChain->Add(file);
	if(fVerbosity>0) {
		std::cout << " *** ArtieData::AddFile(...) *** " << std::endl;
    std::cout << "  adding: " << file << std::endl;  
    std::cout << "   ... total entries=" << fChain->GetEntries() << std::endl;
  }
  TFile f(file);
  if(f.IsZombie()) return;
  fScaler += ((TH1I*)f.Get("Scalers"))->GetBinContent(2)/1e7;
  f.Close();
  return;
}

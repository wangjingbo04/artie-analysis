/*************************************************************************
    > File Name: ArgonAnalyzer.C
    > Author: Jingbo Wang
    > Mail: jiowang@ucdavis.edu 
    > Created Time: Tue Nov  5 16:57:30 2019
 ************************************************************************/
 
#define ArgonAnalyzer_cxx

#include "ArgonAnalyzer.h"

void ArgonAnalyzer::Initialize() {
	// make variable log bins for energy
  const int nbins=1000;        
  double emin = 1.;
  double emax = 1.e6;
  double *ebins    = new double[nbins+1];
  double elogmin = TMath::Log10(emin);
  double elogmax = TMath::Log10(emax);
  double dloge   = (elogmax-elogmin)/((Double_t)nbins);
  for (int i=0;i<=nbins;i++) { 
     double elog = elogmin+ i*dloge;
     ebins[i] = TMath::Exp( TMath::Log(10) * elog ); 
  }
  
 // make linear bins for energy
 const int nbinslinear = 1000;
 const int eminlinear = 0;
 const int emaxlinear = 1e6;
	
	// lAr energy linear bin
	fhEneLinearBin_Lar= new TH1D("EneLinearBin_Lar", "lAr Energy; Energy [eV] from TOF; ;", nbinslinear, eminlinear, emaxlinear); 
	fObjManager->Push(fhEneLinearBin_Lar);
	// lAr energy log bin
	fhEneLogBin_Lar = new TH1D("EneLogBin_Lar","lAr Energy (log bin); Energy [eV] from TOF; ",nbins, ebins);
	fObjManager->Push(fhEneLogBin_Lar);
	// gAr energy linear bin
	fhEneLinearBin_Gar = new TH1D("EneLinearBin_Gar", "gAr Energy; Energy [eV] from TOF; ;", nbinslinear, eminlinear, emaxlinear);
	fObjManager->Push(fhEneLinearBin_Gar);
	// gAr energy log bin
	fhEneLogBin_Gar = new TH1D("EneLogBin_Gar","gAr Energy (log bin); Energy [eV] from TOF; ",nbins, ebins);
	fObjManager->Push(fhEneLogBin_Gar);
	// tranmission vs energy (lAr vs gAr, linear bin)
	fhTransmission_vs_e = new TH1D("transmission_vs_e","Cross-section; Energy [eV]; Cross-section [barn]",nbinslinear, eminlinear, emaxlinear);
	fObjManager->Push(fhTransmission_vs_e);
	// tranmission vs energy (lAr vs gAr, log bin)
	fhTransmission_vs_e_logbin = new TH1D("transmission_vs_e_logbin","Cross-section (log bin); Energy [eV]; Cross-section [barn]",nbins, ebins);
	fObjManager->Push(fhTransmission_vs_e_logbin);
	// argon cross-section (lAr vs gAr, linear bin)
	fhXsec_vs_e = new TH1D("xsec_vs_e","Cross-section; Energy [eV]; Cross-section [barn]",nbinslinear, eminlinear, emaxlinear);
	fObjManager->Push(fhXsec_vs_e);
	// argon cross-section (lAr vs gAr, log bin)
	fhXsec_vs_e_logbin = new TH1D("xsec_vs_e_logbin","Cross-section (log bin); Energy [eV]; Cross-section [barn]",nbins, ebins);
  fObjManager->Push(fhXsec_vs_e_logbin);
}

void ArgonAnalyzer::Execute() {
	
  // Process liquid-argon-fill data
  int normLar = fLiquidArgon->fScaler;   // Get number of beam neutrons 
    
  // examples about how to retrieve information from the tree
  if (fLiquidArgon->fChain == 0) return;
  Long64_t nentries_lar = fLiquidArgon->fChain->GetEntriesFast();
  // Loop over LAr entries
  for (Long64_t jentry=0; jentry<nentries_lar;jentry++) {
  	 if(jentry%100000==0) cout<<"Event "<<jentry<<" starts"<<endl;
     fLiquidArgon->LoadTree(jentry);
     fLiquidArgon->fChain->GetEntry(jentry); 
     double energy_lar = fLiquidArgon->ctofEnergy; // use energy calculated by the unpacker
     // One can also read the raw TOF and do the energy analysis here
     //double tof_lar_raw = fLiquidArgon->ctof; // raw TOF 
     //double tof_lar_corr = fLiquidArgon->ctof_corr; // corrected TOF 
     //double tof_lar_tstamp= fLiquidArgon->timestamp; // time stamp of coincidence events   
     // if (Cut(ientry) < 0) continue;     
     fhEneLinearBin_Lar->Fill(energy_lar, 1./normLar); // linear-bin histogram
     fhEneLogBin_Lar->Fill(energy_lar, 1./normLar); // log-bin histogram
  }
  
  // Process gas-argon-fill data 
  int normGar = fGasArgon->fScaler; // Get number of beam neutrons  
  if (fGasArgon->fChain == 0) return;
  Long64_t nentries_gar = fGasArgon->fChain->GetEntriesFast();
  // Loop over GAr entries
  for (Long64_t jentry=0; jentry<nentries_gar;jentry++) {
  	 if(jentry%100000==0) cout<<"Event "<<jentry<<" starts"<<endl;
     fGasArgon->LoadTree(jentry);
     fGasArgon->fChain->GetEntry(jentry);
     double energy_gar = fGasArgon->ctofEnergy; 
     // if (Cut(ientry) < 0) continue;
     fhEneLinearBin_Gar->Fill(energy_gar, 1./normGar); 
     fhEneLogBin_Gar->Fill(energy_gar, 1./normGar); 
  }
}

void ArgonAnalyzer::Finalize() {
	// 
}

void ArgonAnalyzer::LoadData(TString datatype, ArtieData *data) {
  if(datatype == "LAr") {fLiquidArgon = data;}
  else if(datatype == "GAr") {fGasArgon = data;}
  else {cout<<"Error in ArgonAnalyzer::LoadData(): data type is wrong!"<<endl;}
}



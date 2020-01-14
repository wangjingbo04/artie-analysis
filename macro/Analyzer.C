/*************************************************************************
    > File Name: Analyzer.C
    > Author: Jingbo Wang
    > Mail: jiowang@ucdavis.edu 
    > Created Time: Tue Nov  5 16:57:30 2019
 ************************************************************************/
 
#define Analyzer_cxx

#include "Analyzer.h"

void Analyzer::Initialize() {
	
	cout<<"============= Initialize Analyzer ==============="<<endl;
	
	Parameters::PrintParameters();		
	
	// make variable log bins for energy
  const int nbins=1000;        
  double emin = 1.;
  double emax = 1.e7;
  double *ebins    = new double[nbins+1];
  double elogmin = TMath::Log10(emin);
  double elogmax = TMath::Log10(emax);
  double dloge   = (elogmax-elogmin)/((Double_t)nbins);
  for (int i=0;i<=nbins;i++) {
     double elog = elogmin+ i*dloge;
     ebins[i] = TMath::Exp( TMath::Log(10) * elog );
  }
  
  // make linear bins for energy
  const int nbinslinear = 1e4;
  const int eminlinear = 0;
  const int emaxlinear = 1e7;
  
  // tof linear bin
	fhTofLinearBin= new TH1D(Form("%s_tof_linearbin", fRuntype.Data()), Form("%s TOF; TOF [ns]; ;", fRuntype.Data()), 1e5, 0.0, 1.0e7); ObjectManager::Instance()->Push(fhTofLinearBin);	
	// energy linear bin
	fhEneLinearBin= new TH1D(Form("%s_energy_linearbin", fRuntype.Data()), Form("%s Energy; Energy [eV] from TOF; ;", fRuntype.Data()), nbinslinear, eminlinear, emaxlinear); ObjectManager::Instance()->Push(fhEneLinearBin);
	// energy log bin
	fhEneLogBin = new TH1D(Form("%s_energy_logbin", fRuntype.Data()),Form("%s Energy (log bin); Energy [eV] from TOF; ", fRuntype.Data()),nbins, ebins); ObjectManager::Instance()->Push(fhEneLogBin);
  
  // scaler histograms
  Double_t DeltaT = 5.*3600;
  Int_t nDeltaT = (Int_t) DeltaT / 60.;
  fhScaler = new TH1D(Form("%s_scaler", fRuntype.Data()),"; timestamp (s); a.u.", nDeltaT, 0., DeltaT); ObjectManager::Instance()->Push(fhScaler);
  fht0s = new TH1D(Form("%s_t0s",fRuntype.Data()), "; timestamp (s); t0s", nDeltaT, 0., DeltaT); ObjectManager::Instance()->Push(fht0s);
  fhQbeam = new TH1D(Form("%s_qbeam",fRuntype.Data()), "; timestamp (s); Q_{beam} (a.u.)", nDeltaT, 0., DeltaT); ObjectManager::Instance()->Push(fhQbeam);
  fhClic = new TH1D(Form("%s_clic", fRuntype.Data()), "; timestamp (s); CLIC", nDeltaT, 0., DeltaT); ObjectManager::Instance()->Push(fhClic);
  
  // Retrigger histogram
  fhRetrigger = new TH2D(Form("%s_retrigger", fRuntype.Data()), "; timestamp (ns); islow/islow_last", 1000, 0, 1e7, 100, 0, 3); ObjectManager::Instance()->Push(fhRetrigger);
  
  // Ifast vs islow
  fhIfast_vs_Islow = new TH2D(Form("%s_ifast_vs_islow", fRuntype.Data()), "; islow; ifast", 1000, 0, 70000, 1000, 0, 70000); ObjectManager::Instance()->Push(fhIfast_vs_Islow);
  
  // Total beam charge	
  hQbeamTot = new TH1I(Form("%s_hQbeamTot", fRuntype.Data()), "hQbeamTot", 1, 0, 1); ObjectManager::Instance()->Push(hQbeamTot);
  
}

void Analyzer::Execute() {
	// Get Parameters
	double flightPath = Parameters::GetFlightPath();
	double tofoffset = Parameters::GetTofOffset();
		
  // examples about how to retrieve information from the tree
  if (fEvt->fChain == 0) return;  
  Long64_t nentries = fEvt->fChain->GetEntriesFast();
  Double_t t0s_tot = 0., Qbeam_tot = 0., clic_tot = 0.;
  Double_t t0s_temp = 0, Qbeam_temp = 0., clic_temp = 0.;
  Double_t last_scaler_timestamp = 0.;
  Double_t last_det2_timestamp = 0., last_det2_islow = 0.;
  Double_t last_det3_timestamp = 0., last_det3_islow = 0.;
  Long64_t nbytes = 0, nb = 0;
  Int_t fileId = 0; // sequential file ID in TChain. We need a table to relate fileId and the actual file number
  Int_t fileIndex = 0;
  Int_t runNo = 0;
  
  // Loop over entries
  for (Long64_t jentry=0; jentry<nentries;jentry++) {
  	 if(jentry%100000==0) cout<<"Event "<<jentry<<" starts"<<endl;
     Long64_t ientry = fEvt->LoadTree(jentry);
     if (ientry < 0) break;
     
     nb = fEvt->fChain->GetEntry(jentry); 
     nbytes += nb;
     // check if it's the first event of a file
     if (ientry == 0) {
     	 cout<<"Processing the first event of a new file in a chain"<<endl;
     	 runNo = fEvt->file_RunNumbers.at(fileIndex);
     	 last_scaler_timestamp = 0.;
     	 last_det2_timestamp = 0.;
     	 last_det3_timestamp = 0.;
     	 last_det2_islow = fEvt->islow2;    	 
     	 last_det3_islow = fEvt->islow3;
     	 fileIndex++;
     }
     
//     // fill retrigger-check histograms
//     if(fEvt->det_flag == 2 || fEvt->det_flag == 23) {
//       fEvt->last_timestamp[0] = last_det2_timestamp; // save PMT2's last timestamp to data class
//       fEvt->last_islow[0] = last_det2_islow; // save PMT2's last islow to data class  
//       fhRetrigger->Fill(fEvt->timestamp2 - last_det2_timestamp, fEvt->islow2/last_det2_islow);
//       //cout<<"t, last_t = "<<fEvt->timestamp2<<", "<<last_det2_timestamp<<endl;   
//       fhIfast_vs_Islow->Fill(fEvt->islow2, fEvt->ifast2);
//       last_det2_timestamp = fEvt->timestamp2;
//       last_det2_islow = fEvt->islow2;
//     }
//     if(fEvt->det_flag == 3 || fEvt->det_flag == 23) {
//       fEvt->last_timestamp[1] = last_det3_timestamp; // save PMT3's last timestamp to data class
//       fEvt->last_islow[1] = last_det3_islow; // save PMT3's last islow to data class
//       fhRetrigger->Fill(fEvt->timestamp3 - last_det3_timestamp, fEvt->islow3/last_det3_islow);
//       fhIfast_vs_Islow->Fill(fEvt->islow3, fEvt->ifast3);
//       last_det3_timestamp = fEvt->timestamp3;
//       last_det3_islow = fEvt->islow3; 
//     }

     if(!EventCuts::Instance()->CutScalerTimeStamp(fEvt, runNo)) continue; // scaler timestamp cut
     
     // fill scaler histograms after cut
     fhScaler->Fill(fEvt->scaler_timestamp);
     if(fEvt->scaler_timestamp > last_scaler_timestamp) {
       Int_t bin = fhScaler->FindBin(fEvt->scaler_timestamp);
       if (bin == fhScaler->GetNbinsX()) continue;
       fht0s->SetBinContent(bin-1, fEvt->t0s); t0s_tot += fEvt->t0s;
       fhQbeam->SetBinContent(bin-1, fEvt->Qbeam);
       Qbeam_tot += fEvt->Qbeam;
       fhClic->SetBinContent(bin-1, fEvt->clic);
       clic_tot += fEvt->clic;
       last_scaler_timestamp = fEvt->scaler_timestamp;
     }
     
     // apply event cut
     if(!EventCuts::Instance()->CutEvent(fEvt, runNo)) continue;
     
     // fill TOF and energy histograms	   
     double tof_raw = (fEvt->tof2 + fEvt->tof3)/2;
     double tof_corr = Parameters::CalibrateTOF(tof_raw);
     double energy =  Parameters::GetEnergyFromTOF(flightPath, tof_corr*1.e-3, tofoffset)*1000;
     fhTofLinearBin->Fill(tof_corr);
     fhEneLinearBin->Fill(energy); // linear-bin histogram
     fhEneLogBin->Fill(energy); // log-bin histogram
    
  }
  fEvt->total_qbeam = Qbeam_tot;
  hQbeamTot->SetBinContent(1, Qbeam_tot);
}

void Analyzer::Finalize() {
	// 
}
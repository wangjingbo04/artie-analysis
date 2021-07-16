/*************************************************************************
    > File Name: AnalyzeHisto.C
    > Author: Jingbo Wang
    > Mail: jiowang@ucdavis.edu 
    > Created Time: Tue Nov  5 16:57:30 2019
 ************************************************************************/

#include "../ArtieStyle.C"
#include "Parameters.C"

#include <iostream>
#include <vector>
TRandom3 rand3;
int nEvent = 1e7;
TFile * file_;
TTree * ntuple_;

double tof, tof_meas, tof_cor, energy, energy_cor, energy_conv, binwidth;
double mrfdelay, mrfmedian;
double t0_res, det_res, total_res;
double CarbonCount, vacuumCount, CarbonError, vacuumError;
double CarbonCount_conv, CarbonCount_conv_Error, vacuumCount_conv, vacuumCount_conv_Error;
double transCoeff, transCoeff_cor, transCoeff_conv, transCoeffError;
double CarbonbkgCount, CarbonbkgCount_high, CarbonbkgCount_low, vacuumbkgCount, vacuumbkgCount_high, vacuumbkgCount_low;
double CarbonbkgCountError_high, CarbonbkgCountError_low, vacuumbkgCountError_high, vacuumbkgCountError_low;
double xsec, xsec_cor, xsec_conv, xsecError, xsecError_high, xsecError_low, xsecSysError_high, xsecSysError_low, xsecStatError;
  

// Parameters
int qbeamtot_Carbon = 0;
int qbeamtot_vacuum = 0;
double n_density; // column density
double tofoffset = 0;
double flightPath = 0;
TGraph* grENDF = 0; // ENDF cross-section
TGraph* grWinters = 0; // Winters' argon cross-section measurement
TFile* fCarbonInput = 0;
TFile* fVacuumInput = 0;
TFile* fOutput = 0;

// Moderator response
TFile* fBeamMC;
TH2D* hModFunc;

// Beam energy
TGraph *grBeamEnergy;
TH1D *hBeamEnergy;
double hBeamEnergyLowCut = 1000;
double hBeamEnergyHighCut = 1000000;

// TOF spectra
TH1D *hTof_Vacuum = 0;
TH1D *hTof_Vacuum_Meas = 0;
TH1D *hTof_Vacuum_cor = 0;
TH1D *hTof_Carbon = 0;
TH1D *hTof_Carbon_Meas = 0;
TH1D *hTof_Carbon_cor = 0;

// Transmission VS TOF (linear bin)
TH1D* hTrans_vs_tof = 0; 
TH1D* hTrans_vs_tof_cor = 0; 
TH1D* hTrans_vs_tof_conv = 0; 

// Cross section VS TOF (linear bin)
TH1D *hXsec_vs_tof = 0;
TH1D *hXsec_vs_tof_conv = 0;
TGraphAsymmErrors *grXsec_vs_tof = 0;
TGraphAsymmErrors *grXsec_vs_tof_conv = 0;
TGraphAsymmErrors *grXsec_vs_energy = 0;
TGraphAsymmErrors *grXsec_vs_energy_conv = 0;

// Energy spectra 
TH1D *hEneLinearBin_Carbon = 0;
TH1D *hEneLinearBin_Vacuum = 0;
TH1D *hEneLogBin_Carbon = 0;
TH1D *hEneLogBin_Vacuum = 0;
TH1D *hEneLinearBin_Carbon_conv = 0;
TH1D *hEneLinearBin_Vacuum_conv = 0;
TH1D *hEneLogBin_Carbon_conv = 0;
TH1D *hEneLogBin_Vacuum_conv = 0;
TH1D *hEneLogBin_Carbon_cor = 0;
TH1D *hEneLogBin_Vacuum_cor = 0;

// transmission VS energy
TH1D* hTrans_vs_e_linearbin = 0;
TH1D* hTrans_vs_e_logbin = 0;
TH1D* hTrans_vs_e_logbin_cor = 0;
TH1D* hTrans_vs_e_logbin_conv = 0;

// transmission VS TOF
TH1D* hTrans_vs_tof_linearbin = 0;
TH1D* hTrans_vs_tof_linearbin_cor = 0;
TH1D* hTrans_vs_tof_linearbin_conv = 0;

TGraphAsymmErrors* hXsec_vs_e_linearbin = 0;
TGraphAsymmErrors* grXsec_vs_e_linearbin_conv = 0;
TH1D* hXsec_vs_e_logbin = 0;
TH1D* hXsec_vs_e_logbin_cor = 0;
TH1D* hXsec_vs_e_logbin_conv = 0;

// Functions
void LoadParameters();
void Generate();
void Analyze();
void Draw();
double GetTOFFromEnergy(double l, double e);
double GetEnergyFromTOF(double l, double tof);
double GetTimeSmear(double e, TH2D* hist2d);
double GetMRFMedian(double e, TH2D* hist2d);

//------------------------------------------------------------------------------
// Main function
void toyMCCarbon() {
	file_ = new TFile("carbon_toyMC.root","RECREATE");
  if (! file_) {
    cout << " Analysis::Book :" 
           << " problem creating the ROOT TFile "
           << endl;
    return;
  }
	
	// set styles
	SetArtieStyle();
	
	// Load Parameters
	LoadParameters();
	
	Generate();

	// Calculate argon cross-section
	Analyze();
	
	// Make argon plots
	Draw();
	
	file_->Write();
  file_->Close();
	
}

void LoadParameters() {
	cout<<"Loading parameters..."<<endl;
	
	 // create ntuple
  ntuple_ = new TTree("artie", "");
  ntuple_->Branch("energy",    &energy,     "energy/D");
  ntuple_->Branch("energy_cor",    &energy_cor,     "energy_cor/D");
  ntuple_->Branch("energy_conv",    &energy_conv,     "energy_conv/D");
  ntuple_->Branch("tof",  &tof,   "tof/D");
  ntuple_->Branch("tof_meas",  &tof_meas,   "tof_meas/D");
  ntuple_->Branch("tof_cor",  &tof_cor,   "tof_cor/D");
  //ntuple_->Branch("tof_conv",  &tof_conv,   "tof_conv/D");
	
	//////////////////////////// Make variable log bins for energy //////////////////////
  const int nbins=300;        
  double emin = 1.e3;
  double emax = 2.e5;
  double *ebins    = new double[nbins+1];
  double elogmin = TMath::Log10(emin);
  double elogmax = TMath::Log10(emax);
  double dloge   = (elogmax-elogmin)/((double)nbins);
  for (int i=0;i<=nbins;i++) {
     double elog = elogmin+ i*dloge;
     ebins[i] = TMath::Exp( TMath::Log(10) * elog );
  }
	
	//////////////////////////// Get cross-sections //////////////////////////////////////
  //n_density = Parameters::Instance()->GetColumnDensity("Argon"); 	
  n_density = Parameters::Instance()->GetColumnDensity("Carbon"); 	
  flightPath = Parameters::GetFlightPath();
	tofoffset = Parameters::GetTofOffset();
  //grENDF = Parameters::Instance()->GetENDFArgon();
  grENDF = Parameters::Instance()->GetENDFCarbon();
  grWinters = Parameters::GetWintersXsec();  	
  
  
  //////////////////////////// Get Moderator Function /////////////////////////////////
  //Read in the root file with the dT/T vs En for a 10m flight path from Mocko
  fBeamMC = new TFile("../../TOF_corrections/resolution13a.root");
  hModFunc = (TH2D*)fBeamMC->Get("tally15");
  hModFunc->SetNameTitle("ModeratorFunction_10m", "ModeratorFunction_10m");

  ///////////////////////////// Get Beam Energy MC ///////////////////////////////////
  grBeamEnergy = (TGraph*)fBeamMC->Get("tally5");
  hBeamEnergy = new TH1D("hBeam_Energy", "Beam Energy MC", nbins, ebins);
  auto nPoints = grBeamEnergy->GetN(); // number of points 
  for(int i=0; i < hBeamEnergy->GetNbinsX(); ++i) {
     double x = hBeamEnergy->GetBinCenter(i+1);
     double y = grBeamEnergy->Eval(x);
     double binwidth = hBeamEnergy->GetBinWidth(i+1);
     //if(x>hBeamEnergyLowCut && x<hBeamEnergyHighCut) {}
     hBeamEnergy->Fill(x,y*binwidth); // spectrum from MC simulation
     	//hBeamEnergy->Fill(x,1e-10*binwidth); // flat spectrum
  }
  
  //////////////////////////// TOF histograms ///////////////////////////////////////
  
  hTof_Vacuum = new TH1D("hTof_Vacuum_linear", "hTof_Vacuum_linear", 500, 0.0, 5e4);
	hTof_Vacuum->GetXaxis()->SetTitle("Time-of-Flight [ns]");
  hTof_Vacuum->GetYaxis()->SetTitle("Count [/10ns]");
  hTof_Vacuum_Meas = new TH1D("hTof_Vacuum_Meas_linear", "hTof_Vacuum_Meas_linear", 500, 0.0, 5e4);
  hTof_Vacuum_Meas->GetXaxis()->SetTitle("Time-of-Flight [ns]");
  hTof_Vacuum_Meas->GetYaxis()->SetTitle("Count [/10ns]");
  hTof_Vacuum_cor = new TH1D("hTof_Vacuum_cor_linear", "hTof_Vacuum_cor_linear", 500, 0.0, 5e4);
  hTof_Vacuum_cor->GetXaxis()->SetTitle("Time-of-Flight [ns]");
  hTof_Vacuum_cor->GetYaxis()->SetTitle("Count [/10ns]");
  hTof_Carbon = new TH1D("hTof_Carbon_linear", "hTof_Carbon_linear", 500, 0.0, 5e4);
  hTof_Carbon->GetXaxis()->SetTitle("Time-of-Flight [ns]");
  hTof_Carbon->GetYaxis()->SetTitle("Count [/10ns]");
  hTof_Carbon_Meas = new TH1D("hTof_Carbon_Meas_linear", "hTof_Carbon_Meas_linear", 500, 0.0, 5e4);
  hTof_Carbon_Meas->GetXaxis()->SetTitle("Time-of-Flight [ns]");
  hTof_Carbon_Meas->GetYaxis()->SetTitle("Count [/10ns]");
  hTof_Carbon_cor = new TH1D("hTof_Carbon_cor_linear", "hTof_Carbon_cor_linear", 500, 0.0, 5e4);
  hTof_Carbon_cor->GetXaxis()->SetTitle("Time-of-Flight [ns]");
  hTof_Carbon_cor->GetYaxis()->SetTitle("Count [/10ns]");
  
  ////////////////////////// Tranmission vs energy ///////////////////////////////////////
	hTrans_vs_e_logbin = new TH1D("Trans_vs_e_logbin","Trans_vs_e_logbin", nbins, ebins);
	hTrans_vs_e_logbin->GetXaxis()->SetTitle("Energy [eV]");
	hTrans_vs_e_logbin->GetYaxis()->SetTitle("Transmission");
	hTrans_vs_e_logbin_cor = new TH1D("Trans_vs_e_logbin_cor","Trans_vs_e_logbin_cor", nbins, ebins);
	hTrans_vs_e_logbin_cor->GetXaxis()->SetTitle("Energy [eV]");
	hTrans_vs_e_logbin_cor->GetYaxis()->SetTitle("Transmission");
	hTrans_vs_e_logbin_conv = new TH1D("Trans_vs_e_logbin_conv","Trans_vs_e_logbin_conv", nbins, ebins);
	hTrans_vs_e_logbin_conv->GetXaxis()->SetTitle("Energy [eV]");
	hTrans_vs_e_logbin_conv->GetYaxis()->SetTitle("Transmission");
	
	////////////////////////// Tranmission vs TOF ///////////////////////////////////////
	hTrans_vs_tof_linearbin = new TH1D("Trans_vs_tof_linearbin","Trans_vs_tof_linearbin", 500, 0.0, 5e4);
	hTrans_vs_tof_linearbin->GetXaxis()->SetTitle("TOF [ns]");
	hTrans_vs_tof_linearbin->GetYaxis()->SetTitle("Transmission");
	hTrans_vs_tof_linearbin_cor = new TH1D("Trans_vs_tof_linearbin_cor","Trans_vs_tof_linearbin_cor", 500, 0.0, 5e4);
	hTrans_vs_tof_linearbin_cor->GetXaxis()->SetTitle("TOF [ns]");
	hTrans_vs_tof_linearbin_cor->GetYaxis()->SetTitle("Transmission");
	hTrans_vs_tof_linearbin_conv = new TH1D("Trans_vs_tof_linearbin_conv","Trans_vs_tof_linearbin_conv", 500, 0.0, 5e4);
	hTrans_vs_tof_linearbin_conv->GetXaxis()->SetTitle("TOF [ns]");
	hTrans_vs_tof_linearbin_conv->GetYaxis()->SetTitle("Transmission");
	
	////////////////////////// Energy histograms ////////////////////////////
//  hEneLogBin_Vacuum = new TH1D("Vacuum_energy_logbin", "Energy (log bin)", nbins, ebins);
//  hEneLogBin_Vacuum->GetXaxis()->SetTitle("Energy [eV]");
//  hEneLogBin_Vacuum->GetYaxis()->SetTitle("Count [/bin]");
  hEneLogBin_Vacuum = (TH1D*)hBeamEnergy->Clone();
  hEneLogBin_Vacuum -> SetNameTitle("Vacuum_energy_logbin", "Energy (log bin)");
  hEneLogBin_Vacuum_cor = new TH1D("LGr_energy_logbin_cor", "Energy corrected (log bin)", nbins, ebins);      
  hEneLogBin_Vacuum_cor->GetXaxis()->SetTitle("Energy [eV]");
  hEneLogBin_Vacuum_cor->GetYaxis()->SetTitle("Count [/bin]");
  hEneLogBin_Vacuum_conv = new TH1D("Vacuum_energy_logbin_conv", "Energy convolved (log bin)", nbins, ebins);      
  hEneLogBin_Vacuum_conv->GetXaxis()->SetTitle("Energy [eV]");
  hEneLogBin_Vacuum_conv->GetYaxis()->SetTitle("Count [/bin]");
  hEneLogBin_Carbon = new TH1D("Carbon_energy_logbin", "Energy (log bin)", nbins, ebins);      
  hEneLogBin_Carbon->GetXaxis()->SetTitle("Energy [eV]");
  hEneLogBin_Carbon->GetYaxis()->SetTitle("Count [/bin]");
  hEneLogBin_Carbon_cor = new TH1D("Carbon_energy_logbin_cor", "Energy corrected (log bin)", nbins, ebins);      
  hEneLogBin_Carbon_cor->GetXaxis()->SetTitle("Energy [eV]");
  hEneLogBin_Carbon_cor->GetYaxis()->SetTitle("Count [/bin]");
  hEneLogBin_Carbon_conv = new TH1D("Carbon_energy_logbin_conv", "Energy convolved (log bin)", nbins, ebins);      
  hEneLogBin_Carbon_conv->GetXaxis()->SetTitle("Energy [eV]");
  hEneLogBin_Carbon_conv->GetYaxis()->SetTitle("Count [/bin]");
  
  /////////////////////////// Cross-section vs energy ///////////////////////////////////		
	hXsec_vs_e_logbin = (TH1D*)hEneLogBin_Carbon->Clone();
	hXsec_vs_e_logbin->Reset();
	hXsec_vs_e_logbin->SetNameTitle("xsec_vs_e_logbin","Cross-section (log bin)");
	hXsec_vs_e_logbin->GetXaxis()->SetTitle("Energy [eV]");
	hXsec_vs_e_logbin->GetYaxis()->SetTitle("#sigma_{tot} [barn]");
	hXsec_vs_e_logbin_cor = (TH1D*)hEneLogBin_Carbon->Clone();
	hXsec_vs_e_logbin_cor->Reset();
	hXsec_vs_e_logbin_cor->SetNameTitle("xsec_vs_e_logbin_cor","Cross-section corrected (log bin)");
	hXsec_vs_e_logbin_cor->GetXaxis()->SetTitle("Energy [eV]");
	hXsec_vs_e_logbin_cor->GetYaxis()->SetTitle("#sigma_{tot} [barn]");
	hXsec_vs_e_logbin_conv = (TH1D*)hEneLogBin_Carbon->Clone();
	hXsec_vs_e_logbin_conv->Reset();
	hXsec_vs_e_logbin_conv->SetNameTitle("xsec_vs_e_logbin_conv","Cross-section convoluted (log bin)");
	hXsec_vs_e_logbin_conv->GetXaxis()->SetTitle("Energy [eV]");
	hXsec_vs_e_logbin_conv->GetYaxis()->SetTitle("#sigma_{tot} [barn]");
	

  
}
	
void Generate() {
	
  // ENDF transmission coefficient
  for(int i=0;i<hEneLogBin_Vacuum->GetNbinsX();i++) {  	
    energy = hEneLogBin_Vacuum->GetBinCenter(i+1);
    if(energy<hBeamEnergyLowCut || energy>hBeamEnergyHighCut) continue;
    vacuumCount = hEneLogBin_Vacuum->GetBinContent(i+1);
    transCoeff = exp(-1.0*n_density*grENDF->Eval(energy));	
    hEneLogBin_Carbon->SetBinContent(i+1, vacuumCount*transCoeff); 
    hTrans_vs_e_logbin->SetBinContent(i+1, transCoeff);
  }	
  
  // TOF convolution using MRF

  for(int i=0;i<nEvent;i++) {
  	if(i%1000==0) cout<<"processing "<<i<<"th event"<<endl;
    energy = hEneLogBin_Vacuum->GetRandom();	
    //if(energy<hBeamEnergyLowCut || energy>hBeamEnergyHighCut) continue;
    transCoeff = exp(-1.0*n_density*grENDF->Eval(energy));	
    double alpha = rand3.Uniform(0, 1);
    	
    //tof = GetTOFFromEnergy(63.87, energy/1e3)*1000; // tof is in ns
    tof = GetTOFFromEnergy(63.87, energy/1e3)*1000; // tof is in ns
    
    // MRF smearing
    mrfdelay = GetTimeSmear(energy/1e6, hModFunc);
    mrfmedian = GetMRFMedian(energy/1e6, hModFunc);
    t0_res = rand3.Gaus(0, 52.9);
    det_res = rand3.Gaus(0, 1.8);
    total_res = sqrt(t0_res*t0_res + det_res*det_res);
    tof_meas = tof*(1+mrfdelay) + total_res;
    tof_cor = Parameters::CalibrateTOF(tof_meas);
    energy_cor = Parameters::GetEnergyFromTOF(flightPath, tof_cor*1.e-3, 0)*1000;
    energy_conv = Parameters::GetEnergyFromTOF(flightPath, tof_cor*1.e-3, tofoffset)*1000;
    
    hTof_Vacuum->Fill(tof);
    hTof_Vacuum_Meas->Fill(tof_meas);
    hTof_Vacuum_cor->Fill(tof_cor);
    hEneLogBin_Vacuum_cor->Fill(energy_cor);
    hEneLogBin_Vacuum_conv->Fill(energy_conv);
    if(alpha<transCoeff) {
    	hTof_Carbon->Fill(tof);
    	hTof_Carbon_Meas->Fill(tof_meas);
    	hTof_Carbon_cor->Fill(tof_cor);
    	hEneLogBin_Carbon_cor->Fill(energy_cor);
    	hEneLogBin_Carbon_conv->Fill(energy_conv);
    	ntuple_->Fill();
    }
    
  }
  
}
	
void Analyze() {
	
  //transmission vs tof
  for(int i=0;i<hTof_Vacuum->GetNbinsX();i++) {
  	// real transmission ENDF
    transCoeff = 0.;
//    tof = hTof_Vacuum->GetBinCenter(i+1);
//    energy  = GetEnergyFromTOF(flightPath, tof/1e3)*1e3;
//    if(energy>hBeamEnergyLowCut || energy>hBeamEnergyHighCut) continue;
//    transCoeff = exp(-1.0*n_density*grENDF->Eval(energy));	
//    hTrans_vs_tof_linearbin->SetBinContent(i+1, transCoeff);
    
    CarbonCount = hTof_Carbon->GetBinContent(i+1);
    vacuumCount = hTof_Vacuum->GetBinContent(i+1);
    if(vacuumCount>0.) {
    	transCoeff = CarbonCount*1.0/vacuumCount;
      hTrans_vs_tof_linearbin->SetBinContent(i+1, transCoeff);
    }
    
    // corrected transmission mc
    transCoeff = 1.;
    CarbonCount = hTof_Carbon_cor->GetBinContent(i+1);
    vacuumCount = hTof_Vacuum_cor->GetBinContent(i+1);
    if(vacuumCount>0.) {
    	transCoeff_cor = CarbonCount*1.0/vacuumCount;
      hTrans_vs_tof_linearbin_cor->SetBinContent(i+1, transCoeff_cor);
    } 
  }
  
  //cross section vs energy logbin
  for(int i=0; i<hXsec_vs_e_logbin_cor->GetNbinsX(); i++) { 	  	
  	energy = hXsec_vs_e_logbin_cor->GetBinCenter(i+1);
  	transCoeff_cor = 0.;
  	xsec = 9999;
  	CarbonCount = hEneLogBin_Carbon_cor->GetBinContent(i+1);
    vacuumCount = hEneLogBin_Vacuum_cor->GetBinContent(i+1);     	  
       
    if(vacuumCount>0.) {
    	transCoeff_cor = CarbonCount*1.0/vacuumCount;
      hTrans_vs_e_logbin_cor->SetBinContent(i+1, transCoeff_cor);
    }
    if(transCoeff_cor>0.02) {
      xsec_cor = (-1.0*log(transCoeff_cor))/n_density; 
    }
    else xsec_cor = 9999;
    hXsec_vs_e_logbin_cor->SetBinContent(i+1, xsec_cor);
  }
  
  //convoluted cross section vs energy logbin
  for(int i=0; i<hXsec_vs_e_logbin_cor->GetNbinsX(); i++) { 	  	
  	energy = hXsec_vs_e_logbin_conv->GetBinCenter(i+1);
  	transCoeff_conv = 0.;
  	xsec = 9999;
  	CarbonCount = hEneLogBin_Carbon_conv->GetBinContent(i+1);
    vacuumCount = hEneLogBin_Vacuum_conv->GetBinContent(i+1);     	  
       
    if(vacuumCount>0.) {
    	transCoeff_conv = CarbonCount*1.0/vacuumCount;
      hTrans_vs_e_logbin_conv->SetBinContent(i+1, transCoeff_conv);
    }
    if(transCoeff_conv>0.) {
      xsec_conv = (-1.0*log(transCoeff_conv))/n_density; 
    }
    else xsec_conv = 9999;
    hXsec_vs_e_logbin_conv->SetBinContent(i+1, xsec_conv);
  }
   
}

void Draw() {
	
	TCanvas *c[20];
  TLegend *l[20];
  int ir= 0;
  
  ir++; //c1
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 600, 500);
  c[ir]->SetLogx();
  c[ir]->SetLogy();
  
  hModFunc->Draw("colz");
  file_->cd(); 
  hModFunc->Write();
  c[ir]->Write();
  
  gStyle->SetPalette(50);
  
  ir++; //c2
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 600, 500);
  c[ir]->SetLogx();
  c[ir]->SetLogy();
  //hBeamEnergy->Scale(1e13);
  hEneLogBin_Vacuum->Draw("HIST");
  file_->cd(); hEneLogBin_Vacuum->Write();        
  c[ir]->Print("BeamEnergy.png");
  c[ir]->Write();
  
  ir++; //c3
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 600, 500);
  c[ir]->SetLogx();
  c[ir]->SetLogy();
  grENDF->SetLineWidth(2);
  grENDF->DrawClone("al");
  file_->cd();  grENDF->Write();
  c[ir]->Print("ENDFXsec.png");
  c[ir]->Write();
  
  ir++; //c4
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 600, 500);      
  hTrans_vs_e_logbin->SetLineColor(2);  
  hTrans_vs_e_logbin_cor->SetLineColor(4);
  hTrans_vs_e_logbin->Draw("HIST");      
  hTrans_vs_e_logbin_cor->Draw("histsame");
  hTrans_vs_e_logbin_conv->Draw("histsame");
  l[ir] = new TLegend(0.3,0.7,0.65,0.85);
  l[ir]->AddEntry(hTrans_vs_e_logbin,"real transmission","l");
  l[ir]->AddEntry(hTrans_vs_e_logbin_cor,"corredted transmission","l");
  l[ir]->AddEntry(hTrans_vs_e_logbin_conv,"convoluted transmission","l");
  l[ir]->Draw("same");  
  file_->cd(); hTrans_vs_e_logbin->Write();  hTrans_vs_e_logbin_cor->Write();
  c[ir]->Print("ENDF_transmission.png");
  c[ir]->Write();
  
  ir++; //c5
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 600, 500);
  hTof_Carbon->SetLineColor(1);
  hTof_Carbon_Meas->SetLineColor(2);
  hTof_Carbon_cor->SetLineColor(4);
  hTof_Carbon->Draw("hist");
  hTof_Carbon_Meas->Draw("histSame");
  hTof_Carbon_cor->Draw("histSame");
  l[ir] = new TLegend(0.3,0.7,0.65,0.85);
  l[ir]->AddEntry(hTof_Carbon,"real Carbon TOF","l");
  l[ir]->AddEntry(hTof_Carbon_Meas,"measured Carbon TOF","l");
  l[ir]->AddEntry(hTof_Carbon_cor,"corrected Carbon TOF","l");
  l[ir]->Draw("same");
  file_->cd();
  hTof_Carbon->Write();
  hTof_Carbon_Meas->Write();
  hTof_Carbon_cor->Write();
  c[ir]->Print("TOF.png");
  c[ir]->Write();
  
  ir++; //c6
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 600, 500);
  hTrans_vs_tof_linearbin->SetLineColor(1);
  hTrans_vs_tof_linearbin_cor->SetLineColor(4);
  hTrans_vs_tof_linearbin->Draw("hist");
  hTrans_vs_tof_linearbin_cor->Draw("histSame");
  l[ir] = new TLegend(0.3,0.7,0.65,0.85);
  l[ir]->AddEntry(hTrans_vs_tof_linearbin,"real transmission","l");
  l[ir]->AddEntry(hTrans_vs_tof_linearbin_cor,"corrected transmission","l");
  l[ir]->Draw("same");  
  c[ir]->Print("Transmission.png");
  file_->cd();
  hTrans_vs_tof_linearbin->Write();
  c[ir]->Write();
  
  /////////////////////////// Draw cross-section VS energy log bin //////////////////////////
	ir++;  //c7
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 600, 500);
  c[ir]->cd();
  c[ir]->SetLogx(); c[ir]->SetLogy();  
  hXsec_vs_e_logbin_cor->SetLineColor(2);
  hXsec_vs_e_logbin_cor->SetMarkerStyle(20);
  hXsec_vs_e_logbin_cor->SetMarkerColor(2);
  hXsec_vs_e_logbin_conv->SetLineColor(4);
  hXsec_vs_e_logbin_conv->SetMarkerStyle(20);
  hXsec_vs_e_logbin_conv->SetMarkerColor(4);
 grENDF->DrawClone("al");
  hXsec_vs_e_logbin_cor->Draw("HISTsame");
  hXsec_vs_e_logbin_conv->Draw("HISTsame");
  l[ir] = new TLegend(0.3,0.7,0.65,0.85);
  l[ir]->AddEntry(grENDF,"ENDF Ar-nat","l");
  l[ir]->AddEntry(hXsec_vs_e_logbin_cor,"toy MC, corrected","l");
  l[ir]->AddEntry(hXsec_vs_e_logbin_conv,"toy MC, convoluted","l");
  l[ir]->Draw("same");  
  c[ir]->Print("Cross-section.png");
  file_->cd();
  hXsec_vs_e_logbin_cor->Write();
  hXsec_vs_e_logbin_conv->Write();
  c[ir]->Write();
  
  
}

double GetTOFFromEnergy(double l, double e) { // keV -> us
  double MN = 939.*1000.0;  // keV 
  double C  = 3.e2;         // m / us
  double gamma = sqrt(1-1/(1+e/MN)/(1+e/MN));
  return l/C/gamma; // us
}

double GetEnergyFromTOF(double l, double tof) { // us -> keV                                                                    
  double MN = 939.*1000.0;  // keV                                                                       
  double C  = 300.;         // m / us                                                                                                                                                                                                          
  double beta = (l / (tof)) / C;                                                                        
  double gamma = sqrt(1.0 / (1 - beta*beta));                                                            
  return (gamma - 1.0)*MN;                                                                               
}

double GetTimeSmear(double e, TH2D *hist2d) {
  TAxis *xaxis = hist2d->GetXaxis();
  int binx = xaxis->FindBin(e);
  TH1D* hist_py = hist2d->ProjectionY("", binx, binx+1);
  return hist_py->GetRandom()/(63.87/10); // scaled to 70 m
}

double GetMRFMedian(double e, TH2D* hist2d) {
  TAxis *xaxis = hist2d->GetXaxis();
  int binx = xaxis->FindBin(e);
  TH1D* hist_py = hist2d->ProjectionY("", binx, binx+1);
  int temp_counts = 0;
  int total_counts = hist_py->Integral();
  double median = 0;
  for(int jay=0; jay<hist_py->GetNbinsX(); jay++) { 
      temp_counts += hist_py->GetBinContent(jay+1);
      if(temp_counts >= 0.5*total_counts) {
	      median = hist_py->GetBinCenter(jay+1)/(63.87/10);
	      break;
      }	
  }
  return median;
}

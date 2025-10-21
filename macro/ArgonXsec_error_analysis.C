/*************************************************************************
    > File Name: AnalyzeHisto.C
    > Author: Jingbo Wang
    > Mail: jiowang@ucdavis.edu 
    > Created Time: Tue Nov  5 16:57:30 2019
 ************************************************************************/

#include "AtlasStyle.C"
#include "Parameters.C"

#include <iostream>
#include <vector>

// Parameters
TRandom3 rand3;
double eps = 1.e-100;
double n_LAr; // effective liquid argon density
double tofoffset = 0;
double flightPath = 0;
TGraph* grENDF = 0; // ENDF argon cross-section
TGraph* grENDF_conv = 0; // Convoluted ENDF argon cross-section
TGraph* grENDF_scale2keV = 0;
TGraph* grENDF_conv_scale2keV = 0;
TGraph* grWinters = 0; // Winters' argon cross-section measurement
TGraphErrors* grWinters_scale2keV = 0;
TFile* fLArInput = 0;
TFile* fGArInput = 0;
TFile* fOutput = 0;

// qbeam 
double qbeamtot_lar = 0;
double qbeamtot_gar = 0;
TH1D * hQbeam = new TH1D("qbeam","qbeam", 2, 0, 2);

// Backgrounds
TGraph * grlarbkgCount = 0;
TGraph * grlarbkgCount_high = 0;
TGraph * grlarbkgCount_low = 0;
TGraph * grgarbkgCount = 0;
TGraph * grgarbkgCount_high = 0;
TGraph * grgarbkgCount_low = 0;
//TGraph * grgarbkgCount_tof	=0;
TH1D *hEneLogBin_LAr_bkg = 0;
TH1D *hEneLogBin_LAr_bkg_high = 0;
TH1D *hEneLogBin_LAr_bkg_low = 0;
TH1D *hEneLogBin_GAr_bkg = 0;
TH1D *hEneLogBin_GAr_bkg_high = 0;
TH1D *hEneLogBin_GAr_bkg_low = 0;
//double LAr_bkg_scale = 1385.;
//double GAr_bkg_scale = 1.3;
double LAr_bkg_scale = 1.0;
double GAr_bkg_scale = 1.0;

TGraph * grlarbkgCount_tof = 0;
TGraph * grlarbkgCount_tof_high = 0;
TGraph * grlarbkgCount_tof_low = 0;
TGraph * grgarbkgCount_tof	=0;
TGraph * grgarbkgCount_tof_high = 0;
TGraph * grgarbkgCount_tof_low = 0;

TH1D *hTof_LAr_bkg = 0;
TH1D *hTof_LAr_bkg_high = 0;
TH1D *hTof_LAr_bkg_low = 0;
TH1D *hTof_GAr_bkg = 0;
TH1D *hTof_GAr_bkg_high = 0;
TH1D *hTof_GAr_bkg_low = 0;

// experimental stability measurements
TH1D *hLAr_120minRate = Parameters::GetLAr_120minRate();
TH1D *hAir_120minRate = Parameters::GetAir_120minRate();
double LAr_120minRate_median = 4.49E-5;
double Air_120minRate_median = 8.33E-5;

// Parameter uncertainties
std::vector<double> vec_EffectiveDensityFracErrors = Parameters::GetEffectiveDensityFracErrors();
std::vector<double> vec_LArCount_FillPeriodCut_FracErrors = Parameters::GetLArCount_FillPeriodCut_FracErrors();
std::vector<double> vec_LArCount_IceBuildup_FracErrors = Parameters::GetLArCount_IceBuildup_FracErrors();


// TOF spectra
TH1D *hTof_LAr = 0;
TH1D *hTof_GAr = 0;
TH1D *hTof_LAr_wo_bkg = 0;
TH1D *hTof_GAr_wo_bkg = 0;

// Transmission VS TOF (linear bin)
TH1D* hTrans_vs_tof = 0; // with background
TH1D* hTrans_vs_tof_wo_bkg = 0; // without background
TH1D* hTrans_vs_tof_wo_bkg_bound1 = 0; // without background
TH1D* hTrans_vs_tof_wo_bkg_bound2 = 0; // without background
TGraphAsymmErrors* grTrans_vs_energy_wo_bkg = 0;
TGraphAsymmErrors *grTrans_vs_energy_from_tof_wo_bkg_total_error = 0;

// Transmission from Winters', ENDF, ENDF_conv
TH1D* hTrans_vs_tof_Winters = 0; 
TH1D* hTrans_vs_tof_ENDF = 0; 
TH1D* hTrans_vs_tof_ENDF_conv = 0; 

// Transmission VS energy for Winters', ENDF, ENDF_conv
TGraphErrors *grTrans_vs_energy_Winters = 0;
TGraph *grTrans_vs_energy_ENDF = 0;
TGraph *grTrans_vs_energy_ENDF_conv = 0;

// Cross section VS TOF (linear bin)
TH1D *hXsec_vs_tof = 0;
TH1D *hXsec_vs_tof_wo_bkg = 0;
TGraphAsymmErrors *grXsec_vs_tof = 0;
TGraphAsymmErrors *grXsec_vs_tof_wo_bkg = 0;
TGraphAsymmErrors *grXsec_vs_tof_wo_bkg_total_error = 0;
TGraphAsymmErrors *grXsec_vs_energy = 0;
TGraphAsymmErrors *grXsec_vs_energy_wo_bkg = 0; 
TGraphAsymmErrors *grXsec_vs_energy_from_tof_wo_bkg = 0;
TGraphAsymmErrors *grXsec_vs_energy_from_tof_wo_bkg_total_error = 0;

// toy mc model
TGraphAsymmErrors *grTrans_vs_energy_from_tof_wo_bkg_mc_min = 0;
TGraphAsymmErrors *grTrans_vs_energy_from_tof_wo_bkg_mc_max = 0;
TGraphAsymmErrors *grTrans_vs_energy_from_tof_wo_bkg_mc_minus_1sigma = 0;
TGraphAsymmErrors *grTrans_vs_energy_from_tof_wo_bkg_mc_plus_1sigma = 0;
TGraphAsymmErrors *grXsec_vs_energy_from_tof_wo_bkg_mc_min = 0;
TGraphAsymmErrors *grXsec_vs_energy_from_tof_wo_bkg_mc_max = 0;
TGraphAsymmErrors *grXsec_vs_energy_from_tof_wo_bkg_mc_minus_1sigma = 0;
TGraphAsymmErrors *grXsec_vs_energy_from_tof_wo_bkg_mc_plus_1sigma = 0;

// Energy spectra 
TH1D *hEneLinearBin_LAr = 0;
TH1D *hEneLinearBin_GAr = 0;
TH1D *hEneLogBin_LAr = 0;
TH1D *hEneLogBin_GAr = 0;
TH1D *hEneLinearBin_LAr_wo_bkg = 0;
TH1D *hEneLinearBin_GAr_wo_bkg = 0;
TH1D *hEneLogBin_LAr_wo_bkg = 0;
TH1D *hEneLogBin_GAr_wo_bkg = 0;

// Cross-section VS energy
TH1D* hTrans_vs_e_linearbin = 0;
TH1D* hTrans_vs_e_logbin = 0;
TH1D* hTrans_vs_e_logbin_wo_bkg = 0;

TGraphAsymmErrors* grXsec_vs_e_linearbin = 0;
TGraphAsymmErrors* grXsec_vs_e_linearbin_wo_bkg = 0;
TH1D* hXsec_vs_e_logbin = 0;
TH1D* hXsec_vs_e_logbin_wo_bkg = 0;
TGraphAsymmErrors* grXsec_vs_e_logbin = 0;
TGraphAsymmErrors* grXsec_vs_e_logbin_wo_bkg = 0;
TGraphAsymmErrors* grXsec_vs_e_logbin_wo_bkg_convError = 0;
TGraphAsymmErrors* grXsec_vs_e_logbin_wo_bkg_convCorr = 0;

// toy MC
std::vector<TH1D*> htrans_mc_sys_spread;
std::vector<TH1D*> hxsec_mc_sys_spread;

// Functions
void MergeFiles();
void LoadParameters();
void GetBackgrounds();
void Analyze();
void PrintXsec();
void Draw(); 
double GetXsectionStatisticalErrors(double larCount, double larBkg, 
	                                 double garCount, double garBkg, 
                                   double larQbeam, double garQbeam);
std::vector<double> GetXsectionSystematicErrors(double larCount, double larBkg, double larBkg_high, double larBkg_low,
	                                 double garCount, double garBkg, double garBkg_high, double garBkg_low,
                                   double larQbeam, double garQbeam, 
                                   double xsec, double xsec_low, double xsec_high, TString option);
std::vector<double> GetXsectionTotalErrors(double larCount, double larBkg, double larBkg_high, double larBkg_low,
	                                 double garCount, double garBkg, double garBkg_high, double garBkg_low,
                                   double larQbeam, double garQbeam, 
                                   double xsec, double xsec_low, double xsec_high, TString option);
double GetTransmissionStatisticalErrors(double larCount, double larBkg, 
	                                 double garCount, double garBkg, 
                                   double larQbeam, double garQbeam);
std::vector<double> GetTransmissionSystematicErrors(double larCount, double larBkg, double larBkg_high, double larBkg_low,
	                                 double garCount, double garBkg, double garBkg_high, double garBkg_low,
                                   double larQbeam, double garQbeam, 
                                   double trans, double trans_low, double trans_high, TString option);
std::vector<double> GetTransmissionTotalErrors(double larCount, double larBkg, double larBkg_high, double larBkg_low,
	                                 double garCount, double garBkg, double garBkg_high, double garBkg_low,
                                   double larQbeam, double garQbeam, 
                                   double xsec, double xsec_low, double xsec_high, TString option);
//------------------------------------------------------------------------------
// Main function
void ArgonXsec_error_analysis() {
	// set styles
	SetAtlasStyle();
	
	// Open output files
	fOutput = new TFile("../stage2_result/ArgonXsecErrorAna.root", "recreate");
	
	// Merge files
	MergeFiles();
	fOutput->cd();
	hQbeam->Write();
	
	// Open input files
	fLArInput = new TFile("../stage1_processed/MergedLiquidArgon.root", "read");
	fGArInput = new TFile("../stage1_processed/MergedGaseousArgon.root", "read");
	
	// Load Parameters
	LoadParameters();

	// Calculate argon cross-section
	Analyze();
	
	// Make argon plots
	Draw();
	
	// Print summary of cross sections
	PrintXsec();
	
//	// Close files
//  fLArInput->Close();
//  fGArInput->Close();
//  fOutput->Close();
	
}

void MergeFiles() {
	
	// ========== Merge liquid argon files ================
	TString MergedLArFileName = "../stage1_processed/MergedLiquidArgon.root";	
	TFile larcheck(MergedLArFileName);
	if(!larcheck.IsZombie()) gSystem->Exec(Form("rm %s", MergedLArFileName.Data()));	
	std::vector<int> LArRunNos = Parameters::Instance()->GetLArRuns();
	std::vector<int> GArRunNos = Parameters::Instance()->GetGArRuns();
	TString s = "";
	for(int i=0; i<LArRunNos.size(); i++) {
		TString thisfile = Form("../stage1_processed/Run_%d_output_L1.root", LArRunNos.at(i));
		TFile f(thisfile);
	  if(f.IsZombie()) {
	  	cout<<"Error: File "<<thisfile<<" not found!"<<endl;
      continue;
    }
    //double qbeam_lar = ((TH1I*)f.Get("LAr_hQbeamTot"))->GetBinContent(1)*1.0/1e3; // scaled down by 1e3
    double qbeam_lar = ((TH1I*)f.Get("LAr_hQbeamTot"))->GetBinContent(1)*1.0;
    cout<<"Run "<<LArRunNos.at(i)<<", qbeam_lar = "<<qbeam_lar<<endl;
	  qbeamtot_lar += qbeam_lar;
	  s = s + " " + thisfile;	
	}
	cout<<s.Data()<<endl;
	cout<<"Total liquid argon qbeam =  "<<qbeamtot_lar<<endl;
	hQbeam->SetBinContent(1, qbeamtot_lar);
	gSystem->Exec(Form("hadd %s %s", MergedLArFileName.Data(), s.Data()));
	
	// ========== Merge gaseous argon files ================
	
	TString MergedGArFileName = "../stage1_processed/MergedGaseousArgon.root";	
	TFile garcheck(MergedGArFileName);
	if(!garcheck.IsZombie()) gSystem->Exec(Form("rm %s", MergedGArFileName.Data()));	
	gSystem->Exec(Form("rm %s", MergedGArFileName.Data()));
	s = "";
	for(int i=0; i<GArRunNos.size(); i++) {
		TString thisfile = Form("../stage1_processed/Run_%d_output_L1.root", GArRunNos.at(i));
		TFile f(thisfile);
	  if(f.IsZombie()) {
	  	cout<<"Error: File "<<thisfile<<" not found!"<<endl;
      continue;
    }
	  //double qbeam_gar = ((TH1I*)f.Get("GAr_hQbeamTot"))->GetBinContent(1)*1.0/1e3; // scaled down by 1e3
	  double qbeam_gar = ((TH1I*)f.Get("GAr_hQbeamTot"))->GetBinContent(1);
    cout<<"Run "<<GArRunNos.at(i)<<", qbeam_gar = "<<qbeam_gar<<endl;
	  qbeamtot_gar += qbeam_gar;
	  s = s + " " + thisfile;	
	}
	cout<<s.Data()<<endl;
	cout<<"Total gaseour argon qbeam =  "<<qbeamtot_gar<<endl;
	hQbeam->SetBinContent(2, qbeamtot_gar);
	gSystem->Exec(Form("hadd %s %s", MergedGArFileName.Data(), s.Data()));
	
}

void LoadParameters() {
	//////////////////////////// Get cross-sections from pre-calculated database //////////////////////////////////////
  n_LAr = Parameters::Instance()->GetColumnDensity("Argon"); 	
  flightPath = Parameters::GetFlightPath();
	tofoffset = Parameters::GetTofOffset();
  grENDF = Parameters::Instance()->GetENDFArgon();
  grENDF_conv = Parameters::Instance()->GetENDFArgon_Convoluted();
  grWinters = Parameters::GetWintersXsec();  	
  grENDF_scale2keV = new TGraph(grENDF->GetN());
  for(int i=0;i<grENDF->GetN();i++) {
  	double x = grENDF->GetPointX(i);
  	double y = grENDF->GetPointY(i);
    grENDF_scale2keV->SetPoint(i, x/1000, y);	
  }
  grENDF_conv_scale2keV = new TGraph(grENDF_conv->GetN());
  grENDF_conv_scale2keV->SetTitle("ENDF smered");
  grENDF_conv_scale2keV->SetName("ENDF_smered");
  for(int i=0;i<grENDF_conv->GetN();i++) {
  	double x = grENDF_conv->GetPointX(i);
  	double y = grENDF_conv->GetPointY(i);
    grENDF_conv_scale2keV->SetPoint(i, x/1000, y);	
  }
  grWinters_scale2keV = new TGraphErrors(grWinters->GetN());
  grWinters_scale2keV->SetTitle("Winters cross section in keV");
  grWinters_scale2keV->SetName("Winters_keV");
  for(int i=0;i<grWinters->GetN();i++) {
  	double x = grWinters->GetPointX(i);
  	double y = grWinters->GetPointY(i);
  	double ery = grWinters->GetErrorY(i);
    grWinters_scale2keV->SetPoint(i, x/1000, y);	
    grWinters_scale2keV->SetPointError(i, 0, ery);	
  }
 	
	/////////////////////////// Get TOF spectra from files ///////////////////////////////
  hTof_LAr = (TH1D*)fLArInput->Get("LAr_tof_linearbin");
  hTof_GAr = (TH1D*)fGArInput->Get("GAr_tof_linearbin");
  hTof_LAr->RebinX(2); // this rebinning should not be changed if use Luca's TOF background
  hTof_GAr->RebinX(2); // this rebinning should not be changed if use Luca's TOF background
  hTof_GAr->SetTitle("Time-of-Flight");
	hTof_GAr->GetXaxis()->SetTitle("Time-of-Flight [ns]");
  hTof_GAr->GetYaxis()->SetTitle("Count [/200ns]");
  hTof_LAr->SetTitle("Time-of-Flight");
  hTof_LAr->GetXaxis()->SetTitle("Time-of-Flight [ns]");
  hTof_LAr->GetYaxis()->SetTitle("Count [/200ns]");
  
  /////////////////////////// Tranmission VS TOF (linear bin) //////////////////////////
	hTrans_vs_tof = (TH1D*)hTof_LAr->Clone();
	hTrans_vs_tof->Reset();
	hTrans_vs_tof->SetNameTitle("Trans_vs_tof","Transmission VS TOF (linear bin)");
	hTrans_vs_tof->GetXaxis()->SetTitle("TOF [ns]");
	hTrans_vs_tof->GetYaxis()->SetTitle("Transmission");
	hTrans_vs_tof_wo_bkg = (TH1D*)hTof_LAr->Clone();
	hTrans_vs_tof_wo_bkg->Reset();
	hTrans_vs_tof_wo_bkg->SetNameTitle("Trans_vs_tof_wo_bkg","Transmission_wo_bkg");
	hTrans_vs_tof_wo_bkg->GetXaxis()->SetTitle("TOF [ns]");
	hTrans_vs_tof_wo_bkg->GetYaxis()->SetTitle("Transmission");
	
	hTrans_vs_tof_wo_bkg_bound1 = (TH1D*)hTrans_vs_tof_wo_bkg->Clone();
	hTrans_vs_tof_wo_bkg_bound1->SetNameTitle("Trans_vs_tof_bound1","Transmission VS TOF (linear bin)");
	hTrans_vs_tof_wo_bkg_bound2 = (TH1D*)hTrans_vs_tof_wo_bkg->Clone();
	hTrans_vs_tof_wo_bkg_bound2->SetNameTitle("Trans_vs_tof_bound2","Transmission VS TOF (linear bin)");
	
	
	/////////////////////////// Tranmission VS TOF (Winters, ENDF, ENDF_conv) //////////////////////////
	hTrans_vs_tof_Winters = (TH1D*)hTof_LAr->Clone();
	hTrans_vs_tof_Winters->Reset();
  hTrans_vs_tof_Winters->SetNameTitle("Trans_vs_tof_Winters","Transmission VS TOF (linear bin)");
  hTrans_vs_tof_ENDF = (TH1D*)hTof_LAr->Clone();
	hTrans_vs_tof_ENDF->Reset();
  hTrans_vs_tof_ENDF->SetNameTitle("Trans_vs_tof_ENDF","Transmission VS TOF (linear bin)");
  hTrans_vs_tof_ENDF_conv = (TH1D*)hTof_LAr->Clone();
	hTrans_vs_tof_ENDF_conv->Reset();
  hTrans_vs_tof_ENDF_conv->SetNameTitle("Trans_vs_tof_ENDF_conv","Transmission VS TOF (linear bin)");
  
  /////////////////////////// Tranmission VS energy (Winters, ENDF, ENDF_conv) //////////////////////////
	
	
	/////////////////////////// Cross-section VS TOF (linear bin) //////////////////////////
	hXsec_vs_tof = (TH1D*)hTof_LAr->Clone(); // with bkg
	hXsec_vs_tof->Reset();
	grXsec_vs_tof = new TGraphAsymmErrors();
	grXsec_vs_tof->SetName("xsec_vs_tof");
	grXsec_vs_tof->SetTitle("Cross-section");
	grXsec_vs_tof->GetXaxis()->SetTitle("TOF [ns]");
	grXsec_vs_tof->GetYaxis()->SetTitle("#sigma_{tot} [barn]");
	hXsec_vs_tof_wo_bkg = (TH1D*)hTof_LAr->Clone(); // without bkg
	hXsec_vs_tof_wo_bkg->Reset();
	grXsec_vs_tof_wo_bkg = new TGraphAsymmErrors(hTof_LAr->GetNbinsX());
	grXsec_vs_tof_wo_bkg->SetName("xsec_vs_tof_wo_bkg");
	grXsec_vs_tof_wo_bkg->SetTitle("Cross-section_vs_TOF_wo_bkg");
	grXsec_vs_tof_wo_bkg->GetXaxis()->SetTitle("TOF [ns]");
	grXsec_vs_tof_wo_bkg->GetYaxis()->SetTitle("#sigma_{tot} [barn]");  
	grXsec_vs_tof_wo_bkg_total_error = new TGraphAsymmErrors(hTof_LAr->GetNbinsX());
	grXsec_vs_tof_wo_bkg_total_error->SetName("xsec_vs_tof_wo_bkg_total_error");
	grXsec_vs_tof_wo_bkg_total_error->SetTitle("Cross-section_vs_TOF_wo_bkg_total_error");
	grXsec_vs_tof_wo_bkg_total_error->GetXaxis()->SetTitle("TOF [ns]");
	grXsec_vs_tof_wo_bkg_total_error->GetYaxis()->SetTitle("#sigma_{tot} [barn]"); 
	
	
	/////////////////////////// Cross-section VS Energy (converted from TOF) //////////////////////////
	grXsec_vs_energy = new TGraphAsymmErrors();
	grXsec_vs_energy->SetName("xsec_vs_energy_from_tof");
	grXsec_vs_energy->SetTitle("Cross-section_vs_energy_from_tof");
	grXsec_vs_energy->GetXaxis()->SetTitle("Energy [eV]");
	grXsec_vs_energy->GetYaxis()->SetTitle("#sigma_{tot} [barn]");
	grXsec_vs_energy_wo_bkg = new TGraphAsymmErrors();
	grXsec_vs_energy_wo_bkg->SetName("xsec_vs_energy_from_tof_wo_bkg");
	grXsec_vs_energy_wo_bkg->SetTitle("Cross-section_vs_energy_from_tof_wo_bkg");
	grXsec_vs_energy_wo_bkg->GetXaxis()->SetTitle("Energy [eV]");
	grXsec_vs_energy_wo_bkg->GetYaxis()->SetTitle("#sigma_{tot} [barn]");
	
	////////////////////////// Get energy histograms from files  ////////////////////////////
  hEneLinearBin_LAr = (TH1D*)fLArInput->Get("LAr_energy_linearbin");
  hEneLinearBin_GAr = (TH1D*)fGArInput->Get("GAr_energy_linearbin");
  hEneLogBin_LAr = (TH1D*)fLArInput->Get("LAr_energy_logbin");
  hEneLogBin_GAr = (TH1D*)fGArInput->Get("GAr_energy_logbin");
  hEneLogBin_LAr->RebinX(2);
  hEneLogBin_GAr->RebinX(2);
  hEneLinearBin_LAr->SetNameTitle("LAr_energy_linearbin", "Energy (linear bin)");      
  hEneLinearBin_LAr->GetXaxis()->SetTitle("Energy [eV]");
  hEneLinearBin_LAr->GetYaxis()->SetTitle("Count [/2KeV]");
  hEneLinearBin_GAr->SetNameTitle("GAr_energy_linearbin", "Energy (linear bin)");  
  hEneLinearBin_GAr->GetXaxis()->SetTitle("Energy [eV]");
  hEneLinearBin_GAr->GetYaxis()->SetTitle("Count [/2KeV]");
  hEneLogBin_LAr->SetNameTitle("LAr_energy_logbin", "Energy (log bin)");      
  hEneLogBin_LAr->GetXaxis()->SetTitle("Energy [eV]");
  hEneLogBin_LAr->GetYaxis()->SetTitle("Count [/bin]");
  hEneLogBin_GAr->SetNameTitle("GAr_energy_logbin", "Energy (log bin)");  
  hEneLogBin_GAr->GetXaxis()->SetTitle("Energy [eV]");
  hEneLogBin_GAr->GetYaxis()->SetTitle("Count [/bin]");
  
  
  ////////////////////////// Book background histograms ///////////////////////////////////
  hEneLinearBin_LAr_wo_bkg = (TH1D*)hEneLinearBin_LAr->Clone(); hEneLinearBin_LAr_wo_bkg->Reset();
  hEneLinearBin_LAr_wo_bkg->SetNameTitle("LAr_wo_bkg_linearbin", "LAr_wo_bkg_linearbin");
  hEneLinearBin_GAr_wo_bkg = (TH1D*)hEneLinearBin_LAr->Clone(); hEneLinearBin_GAr_wo_bkg->Reset();
  hEneLinearBin_GAr_wo_bkg->SetNameTitle("GAr_wo_bkg_linearbin", "GAr_wo_bkg_linearbin");
  hEneLogBin_LAr_wo_bkg = (TH1D*)hEneLogBin_LAr->Clone(); hEneLogBin_LAr_wo_bkg->Reset();
  hEneLogBin_LAr_wo_bkg->SetNameTitle("LAr_wo_bkg_logbin", "LAr_wo_bkg_logbin");
  hEneLogBin_GAr_wo_bkg = (TH1D*)hEneLogBin_LAr->Clone(); hEneLogBin_GAr_wo_bkg->Reset();
  hEneLogBin_GAr_wo_bkg->SetNameTitle("GAr_wo_bkg_logbin", "GAr_wo_bkg_logbin");
  hEneLogBin_LAr_bkg = (TH1D*)hEneLogBin_LAr->Clone(); hEneLogBin_LAr_bkg->Reset();
  hEneLogBin_LAr_bkg->SetNameTitle("LAr_bkg_logbin", "LAr_bkg_logbin");
  hEneLogBin_GAr_bkg = (TH1D*)hEneLogBin_LAr->Clone(); hEneLogBin_GAr_wo_bkg->Reset();
  hEneLogBin_GAr_bkg->SetNameTitle("GAr_bkg_logbin", "GAr_bkg_logbin");
  
  hTof_LAr_wo_bkg = (TH1D*)hTof_LAr->Clone(); hTof_LAr_wo_bkg->Reset();
  hTof_LAr_wo_bkg->SetNameTitle("LAr_wo_bkg_tof", "LAr_wo_bkg_tof");
  hTof_GAr_wo_bkg = (TH1D*)hTof_LAr->Clone(); hTof_GAr_wo_bkg->Reset();
  hTof_GAr_wo_bkg->SetNameTitle("GAr_wo_bkg_tof", "GAr_wo_bkg_tof");
  hTof_LAr_bkg = (TH1D*)hTof_LAr->Clone(); hTof_LAr_bkg->Reset();
  hTof_LAr_bkg->SetNameTitle("LAr_bkg_tof", "LAr_bkg_tof");
  hTof_GAr_bkg = (TH1D*)hTof_LAr->Clone(); hTof_GAr_wo_bkg->Reset();
  hTof_GAr_bkg->SetNameTitle("GAr_bkg_tof", "GAr_bkg_tof");
  
  
  ////////////////////////// Tranmission vs energy ///////////////////////////////////////
	hTrans_vs_e_linearbin = (TH1D*)hEneLinearBin_LAr->Clone();
	hTrans_vs_e_linearbin->Reset();
	hTrans_vs_e_linearbin->SetNameTitle("Trans_vs_e_linearbin","Transmission(linear bin)");
	hTrans_vs_e_linearbin->GetXaxis()->SetTitle("Energy [eV]");
	hTrans_vs_e_linearbin->GetYaxis()->SetTitle("Transmission");
	hTrans_vs_e_logbin = (TH1D*)hEneLogBin_LAr->Clone();
	hTrans_vs_e_logbin->Reset();
	hTrans_vs_e_logbin->SetNameTitle("Trans_vs_e_logbin","Transmission(log bin)");
	hTrans_vs_e_logbin->GetXaxis()->SetTitle("Energy [eV]");
	hTrans_vs_e_logbin->GetYaxis()->SetTitle("Transmission");
	hTrans_vs_e_logbin_wo_bkg = (TH1D*)hEneLogBin_LAr->Clone();
	hTrans_vs_e_logbin_wo_bkg->Reset();
	hTrans_vs_e_logbin_wo_bkg->SetNameTitle("Trans_vs_e_logbin_wo_bkg","Transmission(log bin)");
	hTrans_vs_e_logbin_wo_bkg->GetXaxis()->SetTitle("Energy [eV]");
	hTrans_vs_e_logbin_wo_bkg->GetYaxis()->SetTitle("Transmission");
	
	/////////////////////////// Cross-section vs energy ///////////////////////////////////		
	//hXsec_vs_e_linearbin = (TH1D*)hEneLinearBin_LAr->Clone();
	//hXsec_vs_e_linearbin->Reset();
	grXsec_vs_e_linearbin = new TGraphAsymmErrors();  
	grXsec_vs_e_linearbin->SetName("xsec_vs_e_linearbin"); 
	grXsec_vs_e_linearbin->SetTitle("Cross-section (linear bin)");          
	grXsec_vs_e_linearbin->GetXaxis()->SetTitle("Energy [eV]");
	grXsec_vs_e_linearbin->GetYaxis()->SetTitle("#sigma_{tot} [barn]");   
	//grXsec_vs_e_linearbin_wo_bkg = (TH1D*)hEneLinearBin_LAr->Clone();
	//grXsec_vs_e_linearbin_wo_bkg->Reset();
	grXsec_vs_e_linearbin_wo_bkg = new TGraphAsymmErrors();
	grXsec_vs_e_linearbin_wo_bkg->SetName("xsec_vs_e_linearbin_wo_bkg"); 
	grXsec_vs_e_linearbin_wo_bkg->SetTitle("Cross-section (linear bin)");
	grXsec_vs_e_linearbin_wo_bkg->GetXaxis()->SetTitle("Energy [eV]");
	grXsec_vs_e_linearbin_wo_bkg->GetYaxis()->SetTitle("#sigma_{tot} [barn]");  
	
	hXsec_vs_e_logbin = (TH1D*)hEneLogBin_LAr->Clone();
	hXsec_vs_e_logbin->Reset();
	hXsec_vs_e_logbin->SetNameTitle("xsec_vs_e_logbin","Cross-section (log bin)");
	hXsec_vs_e_logbin->GetXaxis()->SetTitle("Energy [eV]");
	hXsec_vs_e_logbin->GetYaxis()->SetTitle("#sigma_{tot} [barn]");
	hXsec_vs_e_logbin_wo_bkg = (TH1D*)hEneLogBin_LAr->Clone();
	hXsec_vs_e_logbin_wo_bkg->Reset();
	hXsec_vs_e_logbin_wo_bkg->SetNameTitle("xsec_vs_e_logbin_wo_bkg","Cross-section after bkg subtraction (log bin)");
	hXsec_vs_e_logbin_wo_bkg->GetXaxis()->SetTitle("Energy [eV]");
	hXsec_vs_e_logbin_wo_bkg->GetYaxis()->SetTitle("#sigma_{tot} [barn]");
  
  TFile* fLAr_bkg = new TFile("../Background/ARTIE_Backgrounds.root", "read");  
//  TFile* fGAr_bkg = new TFile("../Background/ARTIE_Background_GAr_flat.root", "read"); 
  TFile* fGAr_bkg = new TFile("../Background/ARTIE_Backgrounds.root", "read");  
//  TFile* fGAr_bkg = new TFile("../Background/ARTIE_Background_Alum.root", "read");
  grlarbkgCount = (TGraph*)fLAr_bkg->Get("g_LAr_E_bkg");
  grlarbkgCount_high = (TGraph*)fLAr_bkg->Get("g_LAr_E_bkg_up");
  grlarbkgCount_low = (TGraph*)fLAr_bkg->Get("g_LAr_E_bkg_low");
  grgarbkgCount = (TGraph*)fGAr_bkg->Get("g_GAr_E_bkg");
  grgarbkgCount_high = (TGraph*)fGAr_bkg->Get("g_GAr_E_bkg_up");
  grgarbkgCount_low = (TGraph*)fGAr_bkg->Get("g_GAr_E_bkg_low");
  
  // scale backgrounds
  for (int i=0;i<grgarbkgCount->GetN();i++) {
  	grgarbkgCount->SetPointY(i, grgarbkgCount->GetPointY(i)*GAr_bkg_scale);
  	grgarbkgCount_high->SetPointY(i, grgarbkgCount_high->GetPointY(i)*GAr_bkg_scale);
  	grgarbkgCount_low->SetPointY(i, grgarbkgCount_low->GetPointY(i)*GAr_bkg_scale);
  }
  for (int i=0;i<grlarbkgCount->GetN();i++) {
  	grlarbkgCount->SetPointY(i, grlarbkgCount->GetPointY(i)*LAr_bkg_scale);
  	grlarbkgCount_high->SetPointY(i, grlarbkgCount_high->GetPointY(i)*LAr_bkg_scale);
  	grlarbkgCount_low->SetPointY(i, grlarbkgCount_low->GetPointY(i)*LAr_bkg_scale);
  }

  // background in tof
  TFile *fLAr_bkg_tof = new TFile("../Background/ARTIE_Background_tof_LAr_flat.root", "READ");
  TFile* fGAr_bkg_tof = new TFile("../Background/20221207_ARTIE_Background_GAr.root", "READ");
  grlarbkgCount_tof = (TGraph *)fLAr_bkg_tof->Get("grint_TOF");
  grlarbkgCount_tof_high = (TGraph*)fLAr_bkg_tof->Get("grint_TOF_up");
  grlarbkgCount_tof_low = (TGraph*)fLAr_bkg_tof->Get("grint_TOF_low");
  grgarbkgCount_tof = (TGraph*)fGAr_bkg_tof->Get("grint_TOF");
  grgarbkgCount_tof_high = (TGraph*)fGAr_bkg_tof->Get("grint_TOF_up");
  grgarbkgCount_tof_low = (TGraph*)fGAr_bkg_tof->Get("grint_TOF_low");
  
   // scale backgrounds in tof
  for (int i=0;i<grlarbkgCount_tof->GetN();i++) {
  	grgarbkgCount_tof->SetPointY(i, grgarbkgCount_tof->GetPointY(i)*GAr_bkg_scale);
  	grgarbkgCount_tof_high->SetPointY(i, grgarbkgCount_tof_high->GetPointY(i)*GAr_bkg_scale);
  	grgarbkgCount_tof_low->SetPointY(i, grgarbkgCount_tof_low->GetPointY(i)*GAr_bkg_scale);
  }
  for (int i=0;i<grlarbkgCount->GetN();i++) {
  	grlarbkgCount_tof->SetPointY(i, grlarbkgCount_tof->GetPointY(i)*LAr_bkg_scale);
  	grlarbkgCount_tof_high->SetPointY(i, grlarbkgCount_tof_high->GetPointY(i)*LAr_bkg_scale);
  	grlarbkgCount_tof_low->SetPointY(i, grlarbkgCount_tof_low->GetPointY(i)*LAr_bkg_scale);
  }
  
  // Get pre-analyzd beam stability histograms
  hLAr_120minRate = Parameters::GetLAr_120minRate();
  hAir_120minRate = Parameters::GetAir_120minRate();
  	
  
}
	
void Analyze() {
	double tof, energy, binwidth, binLow, binHigh;
	double energyError_minus, energyError_plus;
	double larCount, garCount, larError, garError;
	double larCount_wo_bkg, larCount_wo_bkg_Error, garCount_wo_bkg, garCount_wo_bkg_Error;
	double larCount_wo_bkg_bound1, larCount_wo_bkg_bound2;
	double garCount_wo_bkg_bound1, garCount_wo_bkg_bound2;
	double transCoeff, transCoeff_bound1, transCoeff_bound2;
	double transCoeffError, transCoeff_high, transCoeff_low;
	double larbkgCount, larbkgCount_high, larbkgCount_low, garbkgCount, garbkgCount_high, garbkgCount_low;
	double larbkgCountError_plus, larbkgCountError_minus, garbkgCountError_plus, garbkgCountError_minus;
  double xsec, xsec_low, xsec_high, xsec_bound1, xsec_bound2, xsec_endf, xsec_endf_conv;
  double xsecStatError, xsecError_plus, xsecError_minus;
  double transError_plus, transError_minus;
  
  // Number of events in ROI (30 keV to 70 keV)
  double tof_low = Parameters::GetTOFFromEnergy(flightPath, 70.0, tofoffset);
  double tof_high = Parameters::GetTOFFromEnergy(flightPath, 30.0, tofoffset);
  int tof_bin_low = tof_low*1e3/hTof_LAr->GetBinWidth(1); // bin size is same for all bins
  int tof_bin_high = tof_high*1e3/hTof_LAr->GetBinWidth(1);
  cout<<"ROI in TOF: ("<<tof_low<<", "<<tof_high<<")"<<endl;
  cout<<"ROI in bin: ("<<tof_bin_low<<", "<<tof_bin_high<<")"<<endl;
  cout<<"Number of neutrons in ROI:"<<endl;
  cout<<"liquid argon target: " <<hTof_LAr->Integral(tof_bin_low , tof_bin_high)<<endl;
  cout<<"gaseous argon target: " <<hTof_GAr->Integral(tof_bin_low , tof_bin_high)<<endl;



  // loop over linear TOF bins (apply backkground subtraction)
    
  std::vector<double> vec_tof;
  std::vector<double> vec_xsec_tof;    
  std::vector<double> vec_energy;
  std::vector<double> vec_energy_Error_plus;
  std::vector<double> vec_energy_Error_minus;
  std::vector<double> vec_xsec_tof_stat_error;
  std::vector<double> vec_xsec_tof_total_Error_minus;
  std::vector<double> vec_xsec_tof_total_Error_plus;
  
  std::vector<double> vec_trans_tof; 
  std::vector<double> vec_trans_tof_stat_error;
  std::vector<double> vec_trans_tof_total_Error_minus;
  std::vector<double> vec_trans_tof_total_Error_plus;
  	
  std::vector<double> vec_trans_tof_mc_min, vec_trans_tof_mc_max, vec_trans_tof_mc_minus_1sigma, vec_trans_tof_mc_plus_1sigma;
  std::vector<double> vec_xsec_tof_mc_min, vec_xsec_tof_mc_max, vec_xsec_tof_mc_minus_1sigma, vec_xsec_tof_mc_plus_1sigma;
  	
  for(int i=0; i<=hTof_LAr_wo_bkg->GetNbinsX(); i++) {
  	binwidth = hTof_LAr_wo_bkg->GetBinWidth(i+1);
    binLow =  hTof_LAr_wo_bkg->GetBinLowEdge(i+1);
  	binHigh = binLow + binwidth;
  	
  	tof = hTof_LAr_wo_bkg->GetBinCenter(i+1);
  	energy = Parameters::GetEnergyFromTOF(flightPath, tof*1e-3, tofoffset)*1000;
  	double energyLow = Parameters::GetEnergyFromTOF(flightPath, binHigh*1e-3, tofoffset)*1000;
  	double energyHigh = Parameters::GetEnergyFromTOF(flightPath, binLow*1e-3, tofoffset)*1000;
  	
  	
//  	if(energy<1000) continue;
    transCoeff = 1.;
    xsec = 0;
    larCount = hTof_LAr->GetBinContent(i+1);
    garCount = hTof_GAr->GetBinContent(i+1); 
    
    larError = TMath::Sqrt(larCount)/larCount;
    garError = TMath::Sqrt(garCount)/garCount;
    transCoeffError = sqrt(pow(larError, 2) + pow(garError, 2)); 
    xsecStatError = (1./n_LAr)*transCoeffError;
  	
  	larbkgCount = grlarbkgCount_tof->Eval(tof) * (qbeamtot_lar) / 200 * binwidth; // Luca's TGraphs bkg is in unit of counts/200ns
  	larbkgCount_low = grlarbkgCount_tof_low->Eval(tof) * (qbeamtot_lar) / 200 * binwidth; // Luca's TGraphs bkg is in unit of counts/200ns;
  	larbkgCount_high = grlarbkgCount_tof_high->Eval(tof) * (qbeamtot_lar) / 200 * binwidth; // Luca's TGraphs bkg is in unit of counts/200ns;
  	garbkgCount = grgarbkgCount_tof->Eval(tof) * (qbeamtot_gar) / 200 * binwidth; // Luca's TGraphs bkg is in unit of counts/200ns;
  	garbkgCount_low = grgarbkgCount_tof_low->Eval(tof) * (qbeamtot_gar) / 200 * binwidth; // Luca's TGraphs bkg is in unit of counts/200ns;
  	garbkgCount_high = grgarbkgCount_tof_high->Eval(tof) * (qbeamtot_gar) / 200 * binwidth; // Luca's TGraphs bkg is in unit of counts/200ns;
//  	garbkgCount = (garbkgCount_low+garbkgCount_high)/2; //Use linear average. Luca's value looks like log average
//  	garbkgCount_high = (garbkgCount_high-garbkgCount_low)/1.414 + garbkgCount;
//  	garbkgCount_high = garbkgCount - (garbkgCount_high-garbkgCount_low)/1.414;
  	
  	// background must be greater than 0
  	if(larbkgCount<0) larbkgCount = 0.; 
  	if(garbkgCount<0) garbkgCount = 0.; 
  	if(larbkgCount_low<0) larbkgCount_low = 0.; 
  	if(garbkgCount_low<0) garbkgCount_low = 0.; 
  	if(larbkgCount_high<0) larbkgCount_high = 0.; 
  	if(garbkgCount_high<0) garbkgCount_high = 0.; 
  	
  	// nominal cross section
  	if(larCount < larbkgCount) larbkgCount = larCount-eps;
  	if(garCount < garbkgCount) garbkgCount = garCount-eps;
  	larCount_wo_bkg = larCount - larbkgCount;	
  	garCount_wo_bkg = garCount - garbkgCount;	
  	
  	//cout<<tof<<", "<<larCount<<", "<<larbkgCount<<", "<<garCount<<", "<<garbkgCount<<endl; 
  	hTof_LAr_wo_bkg->SetBinContent(i+1, larCount_wo_bkg);  
    hTof_GAr_wo_bkg->SetBinContent(i+1, garCount_wo_bkg);  
    hTof_LAr_bkg->SetBinContent(i+1, larbkgCount);  
    hTof_GAr_bkg->SetBinContent(i+1, garbkgCount); 
    
    if(garCount_wo_bkg>0.) {
    	transCoeff = larCount_wo_bkg*1.0/garCount_wo_bkg*(qbeamtot_gar*1.0/qbeamtot_lar);
      hTrans_vs_tof_wo_bkg->SetBinContent(i+1, transCoeff);
      hTrans_vs_tof_wo_bkg->SetBinError(i+1, transCoeffError);
    }
    if(transCoeff>0.) {
      xsec = (-1.0*log(transCoeff))/n_LAr; 
      //if(energy>70e3&&energy<85e3) cout<<"nominal: "<<energy<<", "<<larCount/qbeamtot_lar*qbeamtot_gar<<", "<<larbkgCount/qbeamtot_lar*qbeamtot_gar<<", "<<garCount<<", "<<garbkgCount<<endl;
    }
    else xsec = 9999;
    	
    // Get transmission statistical error
    double statError_trans = GetTransmissionStatisticalErrors(larCount, larbkgCount, 
                                      garCount, garbkgCount, 
  	                                  qbeamtot_lar, qbeamtot_gar);
    // Get cross section statistical error
    double statError_xsec = GetXsectionStatisticalErrors(larCount, larbkgCount, 
                                      garCount, garbkgCount, 
  	                                  qbeamtot_lar, qbeamtot_gar);
    	
    if(tof<1e7 && xsec>0 && xsec<=9999) {
    	grXsec_vs_tof_wo_bkg->SetPoint(i, tof, xsec);
    	grXsec_vs_tof_wo_bkg->SetPointError(i, 0, 0, statError_xsec, statError_xsec);
    }
    
    hXsec_vs_tof_wo_bkg->SetBinContent(i+1,xsec);
    hXsec_vs_tof_wo_bkg->SetBinError(i+1, statError_xsec);
    
    // use MC toy model to estimate the systematic error
    
    std::vector<double> vec_transCoeff_mc, vec_xsec_mc;
    std::vector<double> vec_transCoeff_low_mc, vec_transCoeff_high_mc, vec_xsec_low_mc, vec_xsec_high_mc;
    vec_transCoeff_mc.clear();
    vec_xsec_mc.clear();
    vec_transCoeff_low_mc.clear();
    vec_transCoeff_high_mc.clear();
    vec_xsec_low_mc.clear();
    vec_xsec_high_mc.clear();
    double larCount_mc, garCount_mc, larbkgCount_mc, garbkgCount_mc, qbeamtot_lar_mc, qbeamtot_gar_mc;
    double larCount_wo_bkg_mc, garCount_wo_bkg_mc, transCoeff_mc, xsec_mc, n_LAr_mc;
    
    for(int j=0;j<1e3;j++) {
    	larCount_mc = larCount;
    	garCount_mc = garCount;
    	larbkgCount_mc = larbkgCount;
    	garbkgCount_mc = garbkgCount;
    	qbeamtot_lar_mc = qbeamtot_lar;
      qbeamtot_gar_mc = qbeamtot_gar;
    	
    	// generate random background counts
      larbkgCount_mc = rand3.Gaus(larbkgCount, TMath::Max(larbkgCount-larbkgCount_low, larbkgCount_high-larbkgCount));
//      garbkgCount_mc = rand3.Uniform(garbkgCount_low, garbkgCount_high);
      garbkgCount_mc = rand3.Gaus(garbkgCount, TMath::Max(garbkgCount-garbkgCount_low, garbkgCount_high-garbkgCount));
      
    	if(larCount_mc < larbkgCount_mc) larbkgCount_mc = larCount;
    	if(garCount_mc < garbkgCount_mc) garbkgCount_mc = garCount;
    	
    	// apply background subtraction
    	larCount_wo_bkg_mc = larCount_mc - larbkgCount_mc;	
    	garCount_wo_bkg_mc = garCount_mc - garbkgCount_mc;	   	
    	  	
    	// add long-term stability uncertainty to LAr counts (use Tyler's rate histobrams)
    	double LAr_120minRate_Error_Frac = (hLAr_120minRate->GetRandom() - LAr_120minRate_median)/LAr_120minRate_median;
    	larCount_wo_bkg_mc = larCount_wo_bkg_mc*(1+LAr_120minRate_Error_Frac); // may increase or decrease the counts
    	
    	// add liquid fill data selection uncertainty to LAr counts
    	larCount_wo_bkg_mc = larCount_wo_bkg_mc*(1 + TMath::Abs(rand3.Gaus(0, vec_LArCount_FillPeriodCut_FracErrors.at(0)))); // will increase the counts
    	
    	// add average ice-buildup uncertainty to LAr counts
    	larCount_wo_bkg_mc = larCount_wo_bkg_mc*(1 + TMath::Abs(rand3.Gaus(0, vec_LArCount_IceBuildup_FracErrors.at(0)))); // will increase the counts
    	
    	// add long-term stability uncertainty to GAr counts (use Tyler's rate histobrams)
    	double Air_120minRate_Error_Frac = (hAir_120minRate->GetRandom() - Air_120minRate_median)/Air_120minRate_median; 
    	garCount_wo_bkg_mc = garCount_wo_bkg_mc*(1+Air_120minRate_Error_Frac); //may increase or decrease the counts
    	
    	// calculate transmission
    	transCoeff_mc = larCount_wo_bkg_mc*1.0/garCount_wo_bkg_mc*(qbeamtot_gar_mc*1.0/qbeamtot_lar_mc);
    	vec_transCoeff_mc.push_back(transCoeff_mc);
    	
    	// calculate cross section
    	n_LAr_mc = n_LAr*(1 + rand3.Gaus(0, vec_EffectiveDensityFracErrors.at(0)));
    	
    	if(transCoeff_mc>0. && transCoeff_mc<1.0) {
    	  xsec_mc = (-1.0*log(transCoeff_mc))/n_LAr_mc;
      }
      else if(transCoeff_mc==0) xsec_mc = 999;
      else xsec_mc = 0;
      vec_xsec_mc.push_back(xsec_mc);          	
    }
    // also push back the measurement values
    vec_transCoeff_mc.push_back(transCoeff);
    vec_xsec_mc.push_back(xsec);       
    
//    // determine bounds at 16% and 84% percentiles
    int n = vec_transCoeff_mc.size();
    std::sort(vec_transCoeff_mc.begin(),vec_transCoeff_mc.end());
    std::sort(vec_xsec_mc.begin(),vec_xsec_mc.end());
    double transCoeff_mc_median = vec_transCoeff_mc.at(int((n-1)*0.5));
    double transCoeff_mc_min = TMath::Max(eps, vec_transCoeff_mc.at(0)); 
    double transCoeff_mc_max = TMath::Min(1.0, vec_transCoeff_mc.at(n-1)); 
    double xsec_mc_median = (-1.0*log(transCoeff_mc_median))/n_LAr;  
    double xsec_mc_min = (-1.0*log(transCoeff_mc_max))/n_LAr;  
    double xsec_mc_max = (-1.0*log(transCoeff_mc_min))/n_LAr;  
    
//    double transCoeff_mc_minus_1sigma = TMath::Max(eps, vec_transCoeff_mc.at(int((n-1)*0.16))); // 16% of the total entries
//    double transCoeff_mc_plus_1sigma = TMath::Min(1.0, vec_transCoeff_mc.at(int((n-1)*0.84))); // 84% of the total entries
//    double xsec_mc_minus_1sigma = (-1.0*log(transCoeff_mc_plus_1sigma))/n_LAr;  
//    double xsec_mc_plus_1sigma = (-1.0*log(transCoeff_mc_minus_1sigma))/n_LAr; 
    
    // determine the systematic error by (xsec -34% percentile, xsec +34% percentile)
    double deltaxsec = 1e-3, deltatrans = 1e-3;
    int xsecIndex = 0, transIndex = 0;
    for(int m=0; m<n; m++) {    	
      if(vec_transCoeff_mc.at(m) == transCoeff) { 
      	transIndex = m;
      }
      if(vec_xsec_mc.at(m) == xsec) {
      	xsecIndex = m;
      }
    }
    
    double transPercentile = transIndex*1.0/(n-1);
    double transPercentile_minus_1sigma = TMath::Max(0.0, transPercentile - 0.34);
    double transPercentile_plus_1sigma = TMath::Min(1.0, transPercentile + 0.34);
    double transCoeff_mc_minus_1sigma = vec_transCoeff_mc.at(int(n-1)*transPercentile_minus_1sigma);
    double transCoeff_mc_plus_1sigma = vec_transCoeff_mc.at(int(n-1)*transPercentile_plus_1sigma);
    
    double xsecPercentile = xsecIndex*1.0/(n-1);
    double xsecPercentile_minus_1sigma =  TMath::Max(0.0, xsecPercentile - 0.34);
    double xsecPercentile_plus_1sigma = TMath::Min(1.0, xsecPercentile + 0.34);
    double xsec_mc_minus_1sigma = vec_xsec_mc.at(int(n-1)*xsecPercentile_minus_1sigma);
    double xsec_mc_plus_1sigma = vec_xsec_mc.at(int(n-1)*xsecPercentile_plus_1sigma);
    
/*    // determine systematic error using average (a typically way to estimate systematic uncertainty)
    double transCoeff_mc_minus_1sigma = 0;
    double transCoeff_mc_plus_1sigma = 0;
    double xsec_mc_minus_1sigma = 0;
    double xsec_mc_plus_1sigma = 0;
    int n_trans_plus=0, n_trans_minus=0, n_xsec_plus=0, n_xsec_minus=0;
    for(int m=0; m<n; m++) {
      if(vec_transCoeff_mc.at(m)<transCoeff) 	{
      	transCoeff_mc_minus_1sigma += vec_transCoeff_mc.at(m); 
      	vec_transCoeff_low_mc.push_back(vec_transCoeff_mc.at(m));
      	n_trans_minus++;
      }
      else {
      	transCoeff_mc_plus_1sigma += vec_transCoeff_mc.at(m);
      	vec_transCoeff_high_mc.push_back(vec_transCoeff_mc.at(m));
      	n_trans_plus++;
      }
      if(vec_xsec_mc.at(m)<xsec) {
      	xsec_mc_minus_1sigma += vec_xsec_mc.at(m);
      	vec_xsec_low_mc.push_back(vec_xsec_mc.at(m));
      	n_xsec_minus++;
      }
      else {
      	xsec_mc_plus_1sigma += vec_xsec_mc.at(m);
      	vec_xsec_high_mc.push_back(vec_xsec_mc.at(m));
      	n_xsec_plus++;
      }
    } 
    
    // calculate median as errors
    int kk = vec_transCoeff_low_mc.size();
    std::sort(vec_transCoeff_low_mc.begin(),vec_transCoeff_low_mc.end());
    if(kk>0 && (kk%2 != 0)) transCoeff_mc_minus_1sigma = vec_transCoeff_low_mc.at((kk-1)*0.5);
    else if(kk>0 && (kk%2 == 0)) transCoeff_mc_minus_1sigma = (vec_transCoeff_low_mc.at(kk*0.5) + vec_transCoeff_low_mc.at(kk*0.5-1))/2;
    else transCoeff_mc_minus_1sigma = transCoeff_mc;    
    
    
    kk = vec_transCoeff_high_mc.size();
    std::sort(vec_transCoeff_high_mc.begin(),vec_transCoeff_high_mc.end());
    if(kk>0 && (kk%2 != 0)) transCoeff_mc_plus_1sigma = vec_transCoeff_high_mc.at((kk-1)*0.5);
    else if(kk>0 && (kk%2 == 0)) transCoeff_mc_plus_1sigma = (vec_transCoeff_high_mc.at(kk*0.5) + vec_transCoeff_high_mc.at(kk*0.5-1))/2;
    else transCoeff_mc_plus_1sigma = transCoeff_mc;
    
    kk = vec_xsec_low_mc.size();
    std::sort(vec_xsec_low_mc.begin(),vec_xsec_low_mc.end());
    if(kk>0  && (kk%2 != 0)) xsec_mc_minus_1sigma = vec_xsec_low_mc.at((kk-1)*0.5);
    else if(kk>0 && (kk%2 == 0)) xsec_mc_minus_1sigma = (vec_xsec_low_mc.at(kk*0.5) + vec_xsec_low_mc.at(kk*0.5-1))/2;
    else xsec_mc_minus_1sigma = xsec_mc;
    
    kk = vec_xsec_high_mc.size();
    std::sort(vec_xsec_high_mc.begin(),vec_xsec_high_mc.end());
    if(kk>0  && (kk%2 != 0)) xsec_mc_plus_1sigma = vec_xsec_high_mc.at((kk-1)*0.5);
    else if(kk>0 && (kk%2 == 0)) xsec_mc_plus_1sigma = (vec_xsec_high_mc.at(kk*0.5) + vec_xsec_high_mc.at(kk*0.5-1))/2;
    else xsec_mc_plus_1sigma = xsec_mc; */
    
//    transCoeff_mc_minus_1sigma = transCoeff_mc_minus_1sigma/n_trans_minus;
//    transCoeff_mc_plus_1sigma = transCoeff_mc_plus_1sigma/n_trans_plus;
//    xsec_mc_minus_1sigma = xsec_mc_minus_1sigma/n_xsec_minus;
//    xsec_mc_plus_1sigma = xsec_mc_plus_1sigma/n_xsec_plus;
    
    
    if(energy>=20e3 && energy <=70e3) { 
    	//cout<<energy<<", "<<transCoeff<<", "<<transCoeff_mc_minus_1sigma<<", "<<transCoeff_mc_plus_1sigma<<endl;
      cout<<energy/1e3<<", "<<xsec<<", "<<xsec_mc_median<<", "<<xsec_mc_minus_1sigma<<", "<<xsec_mc_plus_1sigma<<endl;
      TH1D* hspread_trans = new TH1D(Form("htrans_spread_energy_%f_keV", energy/1e3), Form("htrans_spread_energy_%f_keV", energy/1e3), 1000, 0, 1);
      TH1D* hspread_xsec = new TH1D(Form("hxsec_spread_energy_%f_keV", energy/1e3), Form("hxsec_spread_energy_%f_keV", energy/1e3), 1000, 0, 1);
      
      //hxsec_mc_sys_spread
      for(int ic=0;ic<vec_transCoeff_mc.size();ic++) {
      	hspread_trans->Fill(vec_transCoeff_mc.at(ic));
      	hspread_xsec->Fill(vec_xsec_mc.at(ic));
      }
      htrans_mc_sys_spread.push_back(hspread_trans);
      hxsec_mc_sys_spread.push_back(hspread_xsec);
    }
    
    // Get transmission total error
    std::vector<double> totalErrors_trans = GetTransmissionTotalErrors(larCount, larbkgCount, larbkgCount_low, larbkgCount_high,
                                                     garCount, garbkgCount, garbkgCount_low, garbkgCount_high,
  	                                                 qbeamtot_lar, qbeamtot_gar,
  	                                                 transCoeff, transCoeff_mc_minus_1sigma, transCoeff_mc_plus_1sigma,"conservative");
    
  	// Get cross section total error                                                 
  	std::vector<double> totalErrors_xsec = GetXsectionTotalErrors(larCount, larbkgCount, larbkgCount_low, larbkgCount_high,
                                                     garCount, garbkgCount, garbkgCount_low, garbkgCount_high,
  	                                                 qbeamtot_lar, qbeamtot_gar,
  	                                                 xsec, xsec_mc_minus_1sigma, xsec_mc_plus_1sigma,"conservative");

    if(tof<1e7 && xsec>0 && xsec<9999) {
    	grXsec_vs_tof_wo_bkg_total_error->SetPoint(i, tof, xsec);
    	grXsec_vs_tof_wo_bkg_total_error->SetPointError(i, 0, 0, totalErrors_xsec.at(0), totalErrors_xsec.at(1));
    }
    
    if(tof<1e7 && xsec>0 && xsec<9999) {
      vec_tof.push_back(tof);
      vec_energy.push_back(energy);
      vec_energy_Error_minus.push_back(energy - energyLow);
      vec_energy_Error_plus.push_back(energyHigh - energy);
      vec_xsec_tof.push_back(xsec);
      vec_xsec_tof_stat_error.push_back(statError_xsec);
      vec_xsec_tof_total_Error_minus.push_back(totalErrors_xsec.at(0));
      vec_xsec_tof_total_Error_plus.push_back(totalErrors_xsec.at(1));
      vec_trans_tof.push_back(transCoeff);
      vec_trans_tof_stat_error.push_back(statError_trans);
      vec_trans_tof_total_Error_minus.push_back(totalErrors_trans.at(0)); // only sys error
      vec_trans_tof_total_Error_plus.push_back(totalErrors_trans.at(1)); // only sys error
      
      vec_trans_tof_mc_min.push_back(transCoeff_mc_min);
      vec_trans_tof_mc_max.push_back(transCoeff_mc_max);
      vec_trans_tof_mc_minus_1sigma.push_back(transCoeff_mc_minus_1sigma);
      vec_trans_tof_mc_plus_1sigma.push_back(transCoeff_mc_plus_1sigma);
      vec_xsec_tof_mc_min.push_back(xsec_mc_min);
      vec_xsec_tof_mc_max.push_back(xsec_mc_max);
      vec_xsec_tof_mc_minus_1sigma.push_back(xsec_mc_minus_1sigma);
      vec_xsec_tof_mc_plus_1sigma.push_back(xsec_mc_plus_1sigma);
    }
    
  }
  fOutput->cd(); hTrans_vs_tof_wo_bkg->Write(); hTrans_vs_tof_wo_bkg_bound1->Write(); hTrans_vs_tof_wo_bkg_bound2->Write(); grXsec_vs_tof_wo_bkg->Write();
  
  // Convert TOF bins to Energy (after background subtraction)
  grTrans_vs_energy_wo_bkg = new TGraphAsymmErrors(vec_tof.size());
  grTrans_vs_energy_wo_bkg->SetName("grTrans_vs_energy_wo_bkg");
  grTrans_vs_energy_wo_bkg->SetTitle("grTrans_vs_energy_wo_bkg");
  
  grXsec_vs_energy_from_tof_wo_bkg = new TGraphAsymmErrors(vec_tof.size());
  grXsec_vs_energy_from_tof_wo_bkg->SetName("grXsec_vs_energy_from_tof_wo_bkg");
  grXsec_vs_energy_from_tof_wo_bkg->SetTitle("grXsec_vs_energy_from_tof_wo_bkg");

  for(int i=0;i<vec_tof.size();i++) {
  	grTrans_vs_energy_wo_bkg->SetPoint(i, vec_energy.at(i)/1e3, vec_trans_tof.at(i));	    
    grTrans_vs_energy_wo_bkg->SetPointError(i, 0, 0, vec_xsec_tof_stat_error.at(i), vec_xsec_tof_stat_error.at(i));
    grXsec_vs_energy_from_tof_wo_bkg->SetPoint(i, vec_energy.at(i)/1e3, vec_xsec_tof.at(i));	    
    grXsec_vs_energy_from_tof_wo_bkg->SetPointError(i, 0, 0, vec_xsec_tof_stat_error.at(i), vec_xsec_tof_stat_error.at(i));
  }
  fOutput->cd(); 
  
  grTrans_vs_energy_wo_bkg->Write(); grXsec_vs_energy_from_tof_wo_bkg->Write();
  
  
  
  // define vectors to store data
  
  grTrans_vs_energy_from_tof_wo_bkg_total_error = new TGraphAsymmErrors(vec_tof.size());
  grTrans_vs_energy_from_tof_wo_bkg_total_error->SetName("grTrans_vs_energy_from_tof_wo_bkg_total_error");
  grTrans_vs_energy_from_tof_wo_bkg_total_error->SetTitle("grTrans_vs_energy_from_tof_wo_bkg_total_error");
  grXsec_vs_energy_from_tof_wo_bkg_total_error = new TGraphAsymmErrors(vec_tof.size());
  grXsec_vs_energy_from_tof_wo_bkg_total_error->SetName("grXsec_vs_energy_from_tof_wo_bkg_total_error");
  grXsec_vs_energy_from_tof_wo_bkg_total_error->SetTitle("grXsec_vs_energy_from_tof_wo_bkg_total_error");
  
  grTrans_vs_energy_from_tof_wo_bkg_mc_min = new TGraphAsymmErrors(vec_tof.size());
  grTrans_vs_energy_from_tof_wo_bkg_mc_min->SetName("grTrans_vs_energy_from_tof_wo_bkg_mc_min");
  grTrans_vs_energy_from_tof_wo_bkg_mc_min->SetTitle("grTrans_vs_energy_from_tof_wo_bkg_mc_min");
  
  grTrans_vs_energy_from_tof_wo_bkg_mc_max = new TGraphAsymmErrors(vec_tof.size());
  grTrans_vs_energy_from_tof_wo_bkg_mc_max->SetName("grTrans_vs_energy_from_tof_wo_bkg_mc_max");
  grTrans_vs_energy_from_tof_wo_bkg_mc_max->SetTitle("grTrans_vs_energy_from_tof_wo_bkg_mc_max");
  
  grTrans_vs_energy_from_tof_wo_bkg_mc_minus_1sigma = new TGraphAsymmErrors(vec_tof.size());
  grTrans_vs_energy_from_tof_wo_bkg_mc_minus_1sigma->SetName("grTrans_vs_energy_from_tof_wo_bkg_mc_minus_1sigma");
  grTrans_vs_energy_from_tof_wo_bkg_mc_minus_1sigma->SetTitle("grTrans_vs_energy_from_tof_wo_bkg_mc_minus_1sigma");
  
  grTrans_vs_energy_from_tof_wo_bkg_mc_plus_1sigma = new TGraphAsymmErrors(vec_tof.size());
  grTrans_vs_energy_from_tof_wo_bkg_mc_plus_1sigma->SetName("grTrans_vs_energy_from_tof_wo_bkg_mc_plus_1sigma");
  grTrans_vs_energy_from_tof_wo_bkg_mc_plus_1sigma->SetTitle("grTrans_vs_energy_from_tof_wo_bkg_mc_plus_1sigma");
  
  grXsec_vs_energy_from_tof_wo_bkg_mc_min = new TGraphAsymmErrors(vec_tof.size());
  grXsec_vs_energy_from_tof_wo_bkg_mc_min->SetName("grXsec_vs_energy_from_tof_wo_bkg_mc_min");
  grXsec_vs_energy_from_tof_wo_bkg_mc_min->SetTitle("grXsec_vs_energy_from_tof_wo_bkg_mc_min");
  
  grXsec_vs_energy_from_tof_wo_bkg_mc_max = new TGraphAsymmErrors(vec_tof.size());
  grXsec_vs_energy_from_tof_wo_bkg_mc_max->SetName("grXsec_vs_energy_from_tof_wo_bkg_mc_max");
  grXsec_vs_energy_from_tof_wo_bkg_mc_max->SetTitle("grXsec_vs_energy_from_tof_wo_bkg_mc_max");
  
  grXsec_vs_energy_from_tof_wo_bkg_mc_minus_1sigma = new TGraphAsymmErrors(vec_tof.size());
  grXsec_vs_energy_from_tof_wo_bkg_mc_minus_1sigma->SetName("grXsec_vs_energy_from_tof_wo_bkg_mc_minus_1sigma");
  grXsec_vs_energy_from_tof_wo_bkg_mc_minus_1sigma->SetTitle("grXsec_vs_energy_from_tof_wo_bkg_mc_minus_1sigma");
  
  grXsec_vs_energy_from_tof_wo_bkg_mc_plus_1sigma = new TGraphAsymmErrors(vec_tof.size());
  grXsec_vs_energy_from_tof_wo_bkg_mc_plus_1sigma->SetName("grXsec_vs_energy_from_tof_wo_bkg_mc_plus_1sigma");
  grXsec_vs_energy_from_tof_wo_bkg_mc_plus_1sigma->SetTitle("grXsec_vs_energy_from_tof_wo_bkg_mc_plus_1sigma");
  
  for(int i=0;i<vec_tof.size();i++) {
  	//if(vec_tof.at(i)>5e7) continue;
  	//tof = vec_tof.at(i)*1e-3;
  	//energy = Parameters::GetEnergyFromTOF(flightPath, tof, tofoffset)*1000;  	
  	energy = vec_energy.at(i)/1e3;
  	energyError_minus = vec_energy_Error_minus.at(i)/1e3;
  	energyError_plus = vec_energy_Error_plus.at(i)/1e3;
  	xsec = vec_xsec_tof.at(i);
  	xsecError_minus = vec_xsec_tof_total_Error_minus.at(i);
    xsecError_plus = vec_xsec_tof_total_Error_plus.at(i);
    grXsec_vs_energy_from_tof_wo_bkg_total_error->SetPoint(i, energy, xsec);	    
    grXsec_vs_energy_from_tof_wo_bkg_total_error->SetPointError(i, energyError_minus, energyError_plus, xsecError_minus, xsecError_plus); 
    transCoeff = vec_trans_tof.at(i);
    transError_minus = vec_trans_tof_total_Error_minus.at(i);
    transError_plus = vec_trans_tof_total_Error_plus.at(i);
    grTrans_vs_energy_from_tof_wo_bkg_total_error->SetPoint(i, energy, transCoeff);	    
    grTrans_vs_energy_from_tof_wo_bkg_total_error->SetPointError(i, energyError_minus, energyError_plus, transError_minus, transError_plus);
    
    grTrans_vs_energy_from_tof_wo_bkg_mc_min->SetPoint(i, energy, vec_trans_tof_mc_min.at(i));
    grTrans_vs_energy_from_tof_wo_bkg_mc_max->SetPoint(i, energy, vec_trans_tof_mc_max.at(i));
    grTrans_vs_energy_from_tof_wo_bkg_mc_minus_1sigma->SetPoint(i, energy, vec_trans_tof_mc_minus_1sigma.at(i));
    grTrans_vs_energy_from_tof_wo_bkg_mc_plus_1sigma->SetPoint(i, energy, vec_trans_tof_mc_plus_1sigma.at(i));
    
    grXsec_vs_energy_from_tof_wo_bkg_mc_min->SetPoint(i, energy, vec_xsec_tof_mc_min.at(i));
    grXsec_vs_energy_from_tof_wo_bkg_mc_max->SetPoint(i, energy, vec_xsec_tof_mc_max.at(i));
    grXsec_vs_energy_from_tof_wo_bkg_mc_minus_1sigma->SetPoint(i, energy, vec_xsec_tof_mc_minus_1sigma.at(i));
    grXsec_vs_energy_from_tof_wo_bkg_mc_plus_1sigma->SetPoint(i, energy, vec_xsec_tof_mc_plus_1sigma.at(i));
        
  }
  for(int i=0;i<vec_tof.size();i++) {
  	if(vec_tof.at(i)>5e7) continue;
  	energy = vec_energy.at(i);
  	if(energy>50e3 && energy <70e3) {
  		cout<<energy<<", "<<vec_xsec_tof.at(i)<<", "<<vec_xsec_tof_mc_minus_1sigma.at(i)<<", "<<vec_xsec_tof_mc_plus_1sigma.at(i)<<endl;  		
  	}
    
  }
  
  fOutput->cd(); 
  grXsec_vs_energy_from_tof_wo_bkg_total_error->Write(); 
  grTrans_vs_energy_from_tof_wo_bkg_total_error->Write();
  grTrans_vs_energy_from_tof_wo_bkg_mc_min->Write();
  grTrans_vs_energy_from_tof_wo_bkg_mc_max->Write();
  grTrans_vs_energy_from_tof_wo_bkg_mc_minus_1sigma->Write();
  grTrans_vs_energy_from_tof_wo_bkg_mc_plus_1sigma->Write();
  grXsec_vs_energy_from_tof_wo_bkg_mc_min->Write();
  grXsec_vs_energy_from_tof_wo_bkg_mc_max->Write();
  grXsec_vs_energy_from_tof_wo_bkg_mc_minus_1sigma->Write();
  grXsec_vs_energy_from_tof_wo_bkg_mc_plus_1sigma->Write();
  for(int i=0;i<htrans_mc_sys_spread.size();i++) {
  	htrans_mc_sys_spread.at(i)->Write();
  	hxsec_mc_sys_spread.at(i)->Write();
  }
 
}

void PrintXsec() {
	cout<<"================= Summary of cross section result =================="<<endl;
	cout<<"E(keV)"<<"\t"<<"Sigma (b)"<<"\t"<<"Stat"<<"\t"<<"Sys_plus"<<"\t"<<"Sys_minus"<<endl;
  for(int i=0;i<grXsec_vs_energy_from_tof_wo_bkg->GetN();i++) {
  	double energy = grXsec_vs_energy_from_tof_wo_bkg->GetPointX(i);
  	if(energy<40 || energy>70) continue; 		
	  double xsec = grXsec_vs_energy_from_tof_wo_bkg->GetPointY(i);
	  double stat_err = grXsec_vs_energy_from_tof_wo_bkg->GetErrorY(i);
	  double tot_err_plus = grXsec_vs_energy_from_tof_wo_bkg_total_error->GetErrorYhigh(i);
	  double tot_err_minus = grXsec_vs_energy_from_tof_wo_bkg_total_error->GetErrorYlow(i);
	  double sys_err_plus = sqrt(tot_err_plus*tot_err_plus - stat_err*stat_err);
	  double sys_err_minus = sqrt(tot_err_minus*tot_err_minus - stat_err*stat_err);
    cout<<energy<<"\t"<<xsec<<"\t"<<stat_err<<"\t"<<sys_err_plus<<"\t"<<sys_err_minus<<endl;
  }
  cout<<"================= End of summary ==================================="<<endl;
}

void Draw() {
	
	TCanvas *c[20];
  TLegend *l[20];
  int ir= 0;
  

  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 700, 500);
  hQbeam->Draw();
	
	/////////////////////////// Draw TOF spectra from files //////////////////////////
  
	ir++; //c1
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 700, 500);
  c[ir]->cd();	   c[ir]->SetLogx(); c[ir]->SetLogy();  
  hTof_GAr->Scale(1.0/qbeamtot_gar);
  hTof_GAr->SetLineColor(4);
  hTof_GAr->SetMarkerStyle(20);
  hTof_GAr->SetMarkerColor(4);  
  hTof_LAr->Scale(1.0/qbeamtot_lar);
  hTof_LAr->SetLineColor(2);
  hTof_LAr->SetMarkerStyle(20);
  hTof_LAr->SetMarkerColor(2);  
  hTof_GAr->GetYaxis()->SetTitle("events/qbeam/200ns");
  hTof_GAr->Draw("HIST"); 
  hTof_LAr->Draw("HISTsame");
  hTof_LAr_bkg->Scale(1.0/qbeamtot_lar);
  hTof_LAr_bkg->Draw("HISTsame");
  hTof_GAr_bkg->Scale(1.0/qbeamtot_gar);
  hTof_GAr_bkg->Draw("HISTsame");
//  TF1* f = new TF1("f", "-0.008*(x-24000)+11.5", 15000, 24000);    
//  f->Draw("same"); 
	l[ir] = new TLegend(0.55,0.7,0.85,0.85);
  l[ir]->AddEntry(hTof_GAr,"GAr-fill","l");
  l[ir]->AddEntry(hTof_LAr,"LAr-fill","l");
  l[ir]->Draw("same");
  fOutput->cd(); c[ir]->Write();
  c[ir]->Print("../stage2_result/c1_TOF_spectra.png");
  hTof_GAr->Write();
  hTof_LAr->Write();
  
  /////////////////////////// Draw Tranmission VS TOF (linear bin) //////////////////////////

	ir++; //c2
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 700, 500);
  c[ir]->cd(); c[ir]->SetLogx();   
  hTrans_vs_tof->SetLineColor(2);
  hTrans_vs_tof->SetMarkerStyle(20);
  hTrans_vs_tof->SetMarkerColor(2);
  hTrans_vs_tof->GetYaxis()->SetRangeUser(0,1);
  //hTrans_vs_tof->Draw("HIST");
  hTrans_vs_tof_wo_bkg->GetXaxis()->SetTitle("TOF (ns)");
  hTrans_vs_tof_wo_bkg->GetYaxis()->SetTitle("Transmission");
  hTrans_vs_tof_wo_bkg->SetLineColor(1);
  hTrans_vs_tof_wo_bkg->SetMarkerStyle(20);
  hTrans_vs_tof_wo_bkg->SetMarkerColor(1);
  hTrans_vs_tof_wo_bkg->GetYaxis()->SetRangeUser(0,1);
  hTrans_vs_tof_wo_bkg->Draw("ep");
  
  double tof = 0.;
  double t = 0.;
  double e = 0.;
  double xsec = 0.;
  for(int i=0;i<hTrans_vs_tof_ENDF->GetNbinsX();i++) {
    tof = hTrans_vs_tof_ENDF->GetBinCenter(i+1);
    e = Parameters::GetEnergyFromTOF(flightPath, tof*1e-3, tofoffset)*1000;
    //ENDF
    xsec = grENDF->Eval(e);
    t = exp(-1.0*xsec*n_LAr);
    hTrans_vs_tof_ENDF->SetBinContent(i+1, t);
    //ENDF_conv (smeared)
    if(e>1e4 && e<1e6) {
    	xsec = grENDF_conv->Eval(e);
      t = exp(-1.0*xsec*n_LAr);
      hTrans_vs_tof_ENDF_conv->SetBinContent(i+1, t);
    }
    
    //Winters
    if(e>5e3 && e<2e6) {
    	xsec = grWinters->Eval(e);
      t = exp(-1.0*xsec*n_LAr);
      hTrans_vs_tof_Winters->SetBinContent(i+1, t);
    }
    
  }
  hTrans_vs_tof_ENDF->SetLineColor(3);
  hTrans_vs_tof_ENDF->Draw("HISTsame");
  hTrans_vs_tof_ENDF_conv->SetLineColor(4);
  hTrans_vs_tof_ENDF_conv->Draw("HISTsame");
  hTrans_vs_tof_Winters->SetLineColor(6);
  hTrans_vs_tof_Winters->Draw("HISTsame");
  
  l[ir] = new TLegend(0.55,0.7,0.85,0.85);
  //l[ir]->AddEntry(hTrans_vs_tof,"ARTIE w/ bkg","l");
  l[ir]->AddEntry(hTrans_vs_tof_wo_bkg,"ARTIE w/o bkg","l");
  l[ir]->AddEntry(hTrans_vs_tof_ENDF,"ENDF","l");
  l[ir]->AddEntry(hTrans_vs_tof_ENDF_conv,"ENDF smeared","l");
  l[ir]->AddEntry(hTrans_vs_tof_Winters,"EXFOR","l");
  l[ir]->Draw("same");
  fOutput->cd(); c[ir]->Write();
  c[ir]->Print("../stage2_result/c2_Transmission_vs_TOF.png");
  
  /////////////////////////// Draw cross-section VS TOF (linear bin) //////////////////////////
  ir++; //c3
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 700, 500);
  c[ir]->cd(); c[ir]->SetLogx(); c[ir]->SetLogy();  
  grWinters->SetMarkerStyle(25);
  grXsec_vs_tof->SetTitle("Cross section VS TOF");
  grXsec_vs_tof->SetLineColor(4);
  grXsec_vs_tof->SetMarkerStyle(20);
  grXsec_vs_tof->SetMarkerColor(4);  
  grXsec_vs_tof->GetXaxis()->SetRangeUser(0,1e7);
  grXsec_vs_tof->GetYaxis()->SetRangeUser(0.01,10);
  grXsec_vs_tof->Draw("AP");
  grXsec_vs_tof_wo_bkg->SetLineColor(2);
  grXsec_vs_tof_wo_bkg->SetMarkerStyle(20);
  grXsec_vs_tof_wo_bkg->SetMarkerColor(2);  
  grXsec_vs_tof_wo_bkg->Draw("PEsame");
  l[ir] = new TLegend(0.55,0.7,0.85,0.85);
  l[ir]->AddEntry(grXsec_vs_tof,"Before bkg subtraction","l");
  l[ir]->AddEntry(grXsec_vs_tof_wo_bkg,"After bkg subtraction","l");
  l[ir]->Draw("same");
  fOutput->cd(); c[ir]->Write();
  c[ir]->Print("../stage2_result/c3_Xsection_vs_TOF.png");
  
  
  ///////////////////////////// Draw energy spectra (log bin) ///////////////////////////////
  ir++;  //c4
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 700, 500);
  c[ir]->cd(); c[ir]->SetLogx(); c[ir]->SetLogy();   
	
  hEneLogBin_GAr->SetLineColor(4);
  hEneLogBin_GAr->Scale(1.0/qbeamtot_gar);  
  hEneLogBin_GAr->Draw("hist");
  hEneLogBin_LAr->Scale(1.0/qbeamtot_lar);  
  hEneLogBin_LAr->SetLineColor(2);
  hEneLogBin_LAr->Draw("histsame"); 
  hEneLogBin_GAr_bkg->Scale(1.0/qbeamtot_gar);
  hEneLogBin_GAr_bkg->SetLineColor(4);
  hEneLogBin_GAr_bkg->SetLineStyle(3);
  hEneLogBin_GAr_bkg->Draw("histsame");
  hEneLogBin_LAr_bkg->SetLineColor(2);
  hEneLogBin_LAr_bkg->SetLineStyle(3);
  hEneLogBin_LAr_bkg->Scale(1.0/qbeamtot_lar);
  hEneLogBin_LAr_bkg->Draw("histsame");
  //hEneLogBin_LAr_wo_bkg->Scale(1.0/qbeamtot_lar);  
  l[ir] = new TLegend(0.55,0.7,0.85,0.85);
  l[ir]->AddEntry(hEneLogBin_GAr,"GAr","l");
  l[ir]->AddEntry(hEneLogBin_LAr,"LAr","l");
  l[ir]->AddEntry(hEneLogBin_GAr_bkg,"GAr_bkg","l");
  l[ir]->AddEntry(hEneLogBin_LAr_bkg,"LAr_bkg","l");
  l[ir]->Draw("same");
  fOutput->cd(); c[ir]->Write();
  c[ir]->Print("../stage2_result/c4_Energy_Spectra.png");
  hEneLogBin_GAr->Write();
  hEneLogBin_LAr->Write();
 
  ////////////////////////// Draw tranmission vs energy (linear bin) ///////////////////////////////////////
	ir++; //c5
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 700, 500);
  c[ir]->cd(); c[ir]->SetLogx();
  hTrans_vs_e_linearbin->SetLineColor(4);
  hTrans_vs_e_linearbin->SetMarkerStyle(20);
  hTrans_vs_e_linearbin->SetMarkerColor(4);
  hTrans_vs_e_linearbin->Draw("hist");
  fOutput->cd(); c[ir]->Write();
  
//	////////////////////////// Draw transmission vs energy, logbin //////////////////////////////////////////
//	ir++; //c6
//  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 700, 500);
//  c[ir]->cd();
//  hTrans_vs_e_logbin->SetLineColor(4);
//  hTrans_vs_e_logbin->SetMarkerStyle(20);
//  hTrans_vs_e_logbin->SetMarkerColor(4);
//  hTrans_vs_e_logbin->Draw("hist");
//  fOutput->cd(); c[ir]->Write(); 
  
  /////////////////////////// Draw Transmission VS energy (converted from TOF) //////////////////////////
  ir++; //c6
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 700, 500);
  c[ir]->cd();
  
  grTrans_vs_energy_from_tof_wo_bkg_total_error->SetLineColor(1);
  grTrans_vs_energy_from_tof_wo_bkg_total_error->SetMarkerStyle(20);
  grTrans_vs_energy_from_tof_wo_bkg_total_error->SetMarkerColor(1);
  grTrans_vs_energy_from_tof_wo_bkg_total_error->GetYaxis()->SetRangeUser(0,1);
  grTrans_vs_energy_from_tof_wo_bkg_total_error->SetFillColor(kGray);
  grTrans_vs_energy_from_tof_wo_bkg_total_error->GetXaxis()->SetRangeUser(20,200);
  grTrans_vs_energy_from_tof_wo_bkg_total_error->GetXaxis()->SetTitle("E(keV)");
  grTrans_vs_energy_from_tof_wo_bkg_total_error->GetYaxis()->SetTitle("Transmission");
  //grTrans_vs_energy_from_tof_wo_bkg_total_error->Draw("ap");
  grTrans_vs_energy_from_tof_wo_bkg_total_error->SetFillColor(kGray);
  
  int nWinters = grWinters_scale2keV->GetN();
  grTrans_vs_energy_Winters = new TGraphErrors(nWinters);
  double xsec_error, t_error;
  for(int i=0;i<nWinters;i++) {
  	
    	e = grWinters_scale2keV->GetPointX(i);
  	  xsec = grWinters_scale2keV->GetPointY(i);
      xsec_error = grWinters_scale2keV->GetErrorY(i);
      t = exp(-1.0*xsec*n_LAr);
      t_error = xsec_error*n_LAr*t;
      grTrans_vs_energy_Winters->SetPoint(i, e, t);
      grTrans_vs_energy_Winters->SetPointError(i, 0, t_error);
    
  }
  
  
  int npoints = grTrans_vs_energy_from_tof_wo_bkg_total_error->GetN();
  grTrans_vs_energy_ENDF = new TGraph(npoints);
  grTrans_vs_energy_ENDF_conv = new TGraph(npoints);
  
  
  for(int i=0;i<npoints;i++) {
  	e = grTrans_vs_energy_from_tof_wo_bkg_total_error->GetPointX(i);
    
    //ENDF
    xsec = grENDF->Eval(e*1e3);
    t = exp(-1.0*xsec*n_LAr);
    grTrans_vs_energy_ENDF->SetPoint(i, e, t);
    //ENDF_conv (smeared)
    if(e>10 && e<1e3) {
    	xsec = grENDF_conv->Eval(e*1e3);
      t = exp(-1.0*xsec*n_LAr);
      grTrans_vs_energy_ENDF_conv->SetPoint(i, e, t);
    }
    else grTrans_vs_energy_ENDF_conv->SetPoint(i, e, 0);
    
//    //Winters
//    if(e>5 && e<2e3) {
//    	xsec = grWinters->Eval(e*1e3);
//      t = exp(-1.0*xsec*n_LAr);
//      grTrans_vs_energy_Winters->SetPoint(i, e, t);
//      grTrans_vs_energy_Winters->SetPointError(i, 0, 0);
//    }
    
  }
  grTrans_vs_energy_ENDF->SetLineWidth(2);
  grTrans_vs_energy_ENDF->SetLineStyle(2);
  grTrans_vs_energy_ENDF->SetLineColor(4);
  grTrans_vs_energy_ENDF->GetYaxis()->SetRangeUser(-0.2,1.1);
  grTrans_vs_energy_ENDF->GetXaxis()->SetLimits(20, 70);
  grTrans_vs_energy_ENDF->GetXaxis()->SetRangeUser(20,70);
  grTrans_vs_energy_ENDF->GetXaxis()->SetTitle("E (keV)");
  grTrans_vs_energy_ENDF->GetYaxis()->SetTitle("Transmission");
//  grTrans_vs_energy_ENDF->GetXaxis()->SetTitleSize(0.07);
//  grTrans_vs_energy_ENDF->GetYaxis()->SetTitleSize(0.07);
//  grTrans_vs_energy_ENDF->GetXaxis()->SetLabelSize(0.07);
//  grTrans_vs_energy_ENDF->GetYaxis()->SetLabelSize(0.07);
//  grTrans_vs_energy_ENDF->GetXaxis()->SetTitleOffset(1.1);
//  grTrans_vs_energy_ENDF->GetYaxis()->SetTitleOffset(1.1);
  grTrans_vs_energy_ENDF->Draw("al");
  
  grTrans_vs_energy_from_tof_wo_bkg_total_error->SetFillColor(kGray);
  grTrans_vs_energy_from_tof_wo_bkg_total_error->Draw("PZsame 2");
  grTrans_vs_energy_ENDF->Draw("lsame");
  
  grTrans_vs_energy_ENDF_conv->SetLineWidth(2);
  grTrans_vs_energy_ENDF_conv->SetLineStyle(1);
  grTrans_vs_energy_ENDF_conv->SetLineColor(4);
  grTrans_vs_energy_ENDF_conv->Draw("lsame");
  
  grTrans_vs_energy_Winters->SetLineWidth(2);
  grTrans_vs_energy_Winters->SetLineStyle(2);
  grTrans_vs_energy_Winters->SetLineColor(2);
  grTrans_vs_energy_Winters->SetMarkerColor(2);
  grTrans_vs_energy_Winters->SetFillColor(kCyan-9);
  grTrans_vs_energy_Winters->Draw("3 same");
  TGraphAsymmErrors* grclone = (TGraphAsymmErrors*)grTrans_vs_energy_Winters->Clone();
  grclone->Draw("l X same");
  
  
  grTrans_vs_energy_wo_bkg->Draw("PZsame");
  
  l[ir] = new TLegend(0.35,0.2,0.75,0.5);
  //l[ir]->AddEntry(hTrans_vs_tof,"ARTIE w/ bkg","l");
  //l[ir]->AddEntry(hTrans_vs_tof_ENDF,"ENDF","l");
  l[ir]->AddEntry(grTrans_vs_energy_ENDF,"ENDF unsmeared","l");
  l[ir]->AddEntry(grTrans_vs_energy_ENDF_conv,"ENDF smeared","l");
  l[ir]->AddEntry(grTrans_vs_energy_Winters,"EXFOR","lf");
  l[ir]->AddEntry(grTrans_vs_energy_from_tof_wo_bkg_total_error,"ARTIE","p");
  l[ir]->AddEntry(grTrans_vs_energy_from_tof_wo_bkg_total_error,"Total uncertainty","f");
  
  l[ir]->Draw("same");
  gPad->RedrawAxis();
  fOutput->cd(); c[ir]->Write();
  c[ir]->Print("../stage2_result/c2_Transmission_vs_TOF.png");
  
  
  ofstream outfile;
  outfile.open("Transmission.txt", ios::out);
  outfile<<"energy (keV)"<<"\t"<<"transmission"<<"\t"<<"error_high"<<"\t"<<"error_low"<<endl;
  for(int i=0;i<npoints;i++) {
    outfile<<grTrans_vs_energy_from_tof_wo_bkg_total_error->GetPointX(i)<<"\t"
    <<grTrans_vs_energy_from_tof_wo_bkg_total_error->GetPointY(i)<<"\t"
    <<grTrans_vs_energy_from_tof_wo_bkg_total_error->GetErrorYhigh(i)<<"\t"
    <<grTrans_vs_energy_from_tof_wo_bkg_total_error->GetErrorYlow(i)<<endl;
  }
  outfile.close();
  TFile *f2 = new TFile("Transmission.root", "recreate");
  grTrans_vs_energy_from_tof_wo_bkg_total_error->Write();
  f2->Write();
  f2->Close();
  
  /////////////////////////// Draw cross-section VS energy (converted from TOF) //////////////////////////
  ir++; //c7
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 700, 500);
  c[ir]->cd();
  c[ir]->SetLogy();  
  TGaxis::SetMaxDigits(3);
  grENDF_scale2keV->SetTitle("");
  grENDF_scale2keV->SetName("ENDF_unsmeared");
  grENDF_scale2keV->GetXaxis()->SetTitle("E (keV)");
//  grENDF_scale2keV->GetXaxis()->SetTitleSize(0.07);
//  grENDF_scale2keV->GetYaxis()->SetTitleSize(0.07);
//  grENDF_scale2keV->GetXaxis()->SetLabelSize(0.07);
//  grENDF_scale2keV->GetYaxis()->SetLabelSize(0.07);
//  grENDF_scale2keV->GetXaxis()->SetTitleOffset(1.1);
//  grENDF_scale2keV->GetYaxis()->SetTitleOffset(1.1);
  grENDF_scale2keV->GetXaxis()->SetNdivisions(505);
  grENDF_scale2keV->GetXaxis()->SetRangeUser(20, 70);
  grENDF_scale2keV->GetYaxis()->SetTitle("#sigma_{tot} (b)");
  //grENDF_scale2keV->GetYaxis()->SetRangeUser(-0.04, 0.6);
  grENDF_scale2keV->GetYaxis()->SetRangeUser(1e-2, 8);
  grENDF_scale2keV-> GetXaxis()->SetNdivisions(510, kTRUE);
  grENDF_scale2keV->SetLineWidth(2);
  grENDF_scale2keV->SetLineStyle(2);
  grENDF_scale2keV->SetLineColor(4);
  grENDF_scale2keV->DrawClone("al");
  grENDF_conv_scale2keV->SetLineWidth(2);
  grENDF_conv_scale2keV->SetLineStyle(1);
  grENDF_conv_scale2keV->SetLineColor(4);
  grENDF_conv_scale2keV->Draw("lsame");
  grWinters_scale2keV->SetLineWidth(2);
  grWinters_scale2keV->SetLineStyle(2);
  grWinters_scale2keV->SetLineColor(2);
  grWinters_scale2keV->SetFillColor(kCyan-9);
  grWinters_scale2keV->Draw("lsame 3");
  
  grXsec_vs_energy_from_tof_wo_bkg_total_error->SetFillColor(kGray);
  grXsec_vs_energy_from_tof_wo_bkg_total_error->Draw("PZsame 2");
  
  grXsec_vs_energy_from_tof_wo_bkg->SetLineColor(1);
  grXsec_vs_energy_from_tof_wo_bkg->SetMarkerStyle(20);
  grXsec_vs_energy_from_tof_wo_bkg->SetMarkerSize(1.0);
  grXsec_vs_energy_from_tof_wo_bkg->SetMarkerColor(1);
  //grXsec_vs_energy_from_tof_wo_bkg->SetFillColor(kGreen-10);
  //grXsec_vs_energy_from_tof_wo_bkg->Draw("PZsame E3");
  grXsec_vs_energy_from_tof_wo_bkg->Draw("PZSame");  
  

  grENDF_scale2keV->DrawClone("lsame");
  grENDF_conv_scale2keV->Draw("lsame");
  grWinters_scale2keV->Draw("lsame");
  
  fOutput->cd();
  grENDF_scale2keV->Write();
  grENDF_conv_scale2keV->Write();
  grWinters_scale2keV->Write();
  
  l[ir] = new TLegend(0.3,0.6,0.7,0.9);
  //l[ir]->SetTextSize(0.07);
  l[ir]->AddEntry(grENDF_scale2keV,"ENDF unsmeared","l");
  l[ir]->AddEntry(grENDF_conv_scale2keV,"ENDF smeared","l");
  l[ir]->AddEntry(grWinters_scale2keV,"EXFOR","lf");
  l[ir]->AddEntry(grXsec_vs_energy_from_tof_wo_bkg,"ARTIE","pe");
  l[ir]->AddEntry(grXsec_vs_energy_from_tof_wo_bkg_total_error,"Total uncertainty","f");
  l[ir]->Draw("same");
  gPad->RedrawAxis();
  fOutput->cd(); c[ir]->Write();
   
}

double GetXsectionStatisticalErrors(double larCount, double larBkg, 
	                                 double garCount, double garBkg, 
                                   double larQbeam, double garQbeam) {

  double larError_frac = sqrt(larCount)/(larCount-larBkg);
  double garError_frac = sqrt(garCount)/(garCount-garBkg);
  double larbkgError_frac = sqrt(larBkg)/(larCount-larBkg);
  double garbkgError_frac = sqrt(garBkg)/(garCount-garBkg);
  double larQbeamError_frac = sqrt(larQbeam)/larQbeam;
  double garQbeamError_frac = sqrt(garQbeam)/garQbeam;
  double statError_transmission_frac = sqrt(TMath::Power(larError_frac, 2) 
  	                                        + TMath::Power(garError_frac, 2) 
                                            + TMath::Power(larbkgError_frac, 2) 
                                            + TMath::Power(garbkgError_frac, 2) 
                                            + TMath::Power(larQbeamError_frac, 2) 
                                            + TMath::Power(garQbeamError_frac, 2)
                                          );
  double statError_xsection_abs = 1.0/n_LAr * statError_transmission_frac;
  
  return statError_xsection_abs;
}

std::vector<double> GetXsectionSystematicErrors(double larCount, double larBkg, double larBkg_high, double larBkg_low,
	                                 double garCount, double garBkg, double garBkg_high, double garBkg_low,
                                   double larQbeam, double garQbeam, 
                                   double xsec, double xsec_low, double xsec_high, TString option) {
  double larbkgError_frac = sqrt(larBkg)/(larCount-larBkg);
  double garbkgError_frac = sqrt(garBkg)/(garCount-garBkg);
  double larbkgError_minus_frac, larbkgError_plus_frac, garbkgError_minus_frac, garbkgError_plus_frac;
  double sysError_transmission_minus_frac, sysError_transmission_plus_frac;
  double sysError_xsection_bkg_minus_abs, sysError_xsection_bkg_plus_abs;
  double sysError_xsection_minus_abs, sysError_xsection_plus_abs;
  if(option=="normal") {
  	larbkgError_minus_frac = (larBkg-larBkg_low)/(larCount-larBkg);
    larbkgError_plus_frac = (larBkg_high-larBkg)/(larCount-larBkg); 
    garbkgError_minus_frac = (garBkg-garBkg_low)/(garCount-garBkg);
    garbkgError_plus_frac = (garBkg_high-garBkg)/(garCount-garBkg);	
    
  	sysError_transmission_minus_frac = sqrt(TMath::Power(larbkgError_plus_frac, 2) 
    	                                      + TMath::Power(garbkgError_minus_frac, 2) 
                                          );
    sysError_transmission_plus_frac = sqrt(TMath::Power(larbkgError_minus_frac, 2) 
                                           	+ TMath::Power(garbkgError_plus_frac, 2)
                                          );
    // calculate systematic error due to background modeling
    sysError_xsection_bkg_minus_abs = 1.0/n_LAr * sysError_transmission_plus_frac; //anti-correlated
    sysError_xsection_bkg_plus_abs = 1.0/n_LAr * sysError_transmission_minus_frac; // anti-correlated
  
    // get systematic errors from the Parameter.C
    sysError_xsection_minus_abs = Parameters::GetSystematicError_minus()*xsec;
    sysError_xsection_plus_abs = Parameters::GetSystematicError_plus()*xsec;
    	
    // calculate total systematic errors
    sysError_xsection_minus_abs = sqrt(TMath::Power(sysError_xsection_bkg_minus_abs, 2) + TMath::Power(sysError_xsection_minus_abs, 2));
    sysError_xsection_plus_abs = sqrt(TMath::Power(sysError_xsection_bkg_plus_abs, 2) + TMath::Power(sysError_xsection_plus_abs, 2));
  }  
  
  else if(option=="conservative") {
    	
    // calculate total systematic errors
    sysError_xsection_minus_abs = xsec - xsec_low;
    sysError_xsection_plus_abs = xsec_high - xsec;
  }
  else cout<<"Error in GetXsectionSystematicErrors(): Wrong option for error calculation!"<<endl;
  std::vector<double> sysErrors = {sysError_xsection_minus_abs, sysError_xsection_plus_abs};
  return sysErrors;
                                 	
}

std::vector<double> GetXsectionTotalErrors(double larCount, double larBkg, double larBkg_high, double larBkg_low,
	                                 double garCount, double garBkg, double garBkg_high, double garBkg_low,
                                   double larQbeam, double garQbeam, 
                                   double xsec, double xsec_low, double xsec_high, TString option) {
  double statError = GetXsectionStatisticalErrors(larCount, larBkg, 
	                                 garCount, garBkg, 
                                   larQbeam, garQbeam);
  
  std::vector<double> sysErrors = GetXsectionSystematicErrors(larCount, larBkg, larBkg_high, larBkg_low,
	                                 garCount, garBkg, garBkg_high, garBkg_low,
                                   larQbeam, garQbeam, 
                                   xsec, xsec_low, xsec_high, option);
  
  double sysError_minus = sysErrors.at(0);
  double sysError_plus = sysErrors.at(1);
  
  std::vector<double> totalErrors = {sqrt(TMath::Power(statError, 2) + TMath::Power(sysError_minus, 2)), sqrt(TMath::Power(statError, 2) + TMath::Power(sysError_plus, 2))};
  return totalErrors;
}

double GetTransmissionStatisticalErrors(double larCount, double larBkg, 
	                                 double garCount, double garBkg, 
                                   double larQbeam, double garQbeam) {
  double transCoeff = (larCount-larBkg)*1.0/(garCount-garBkg)*(garQbeam*1.0/larQbeam);
  double larError_frac = sqrt(larCount)/(larCount-larBkg);
  double garError_frac = sqrt(garCount)/(garCount-garBkg);
  double larbkgError_frac = sqrt(larBkg)/(larCount-larBkg);
  double garbkgError_frac = sqrt(garBkg)/(garCount-garBkg);
  double larQbeamError_frac = sqrt(larQbeam)/larQbeam;
  double garQbeamError_frac = sqrt(garQbeam)/garQbeam;
  double statError_transmission_frac = sqrt(TMath::Power(larError_frac, 2) 
  	                                        + TMath::Power(garError_frac, 2) 
                                            + TMath::Power(larbkgError_frac, 2) 
                                            + TMath::Power(garbkgError_frac, 2) 
                                            + TMath::Power(larQbeamError_frac, 2) 
                                            + TMath::Power(garQbeamError_frac, 2)
                                          );
 // double statError_xsection_abs = 1.0/n_LAr * statError_transmission_frac;
  double statError_transmission_abs =  transCoeff * statError_transmission_frac;
  
  return statError_transmission_abs;
}

std::vector<double> GetTransmissionSystematicErrors(double larCount, double larBkg, double larBkg_high, double larBkg_low,
	                                 double garCount, double garBkg, double garBkg_high, double garBkg_low,
                                   double larQbeam, double garQbeam, 
                                   double trans, double trans_low, double trans_high, TString option) {
  double sysError_xsection_minus_abs, sysError_xsection_plus_abs; //separately calculated. 
  double totalError_xsection_minus_abs, totalError_xsection_plus_abs;
  if(option=="normal") {
    cout<<"GetTransmissionSystematicErrors: Do nothing"<<endl;
  }
  else if(option=="conservative") {
    sysError_xsection_minus_abs = trans - trans_low; 
    sysError_xsection_plus_abs = trans_high - trans; 
    
  }
  else cout<<"Error in GetXsectionTotalErrors(): Wrong option for error calculation!"<<endl;
  
  std::vector<double> sysErrors = {sysError_xsection_minus_abs, sysError_xsection_plus_abs};
  return sysErrors;
}

std::vector<double> GetTransmissionTotalErrors(double larCount, double larBkg, double larBkg_high, double larBkg_low,
	                                 double garCount, double garBkg, double garBkg_high, double garBkg_low,
                                   double larQbeam, double garQbeam, 
                                   double trans, double trans_low, double trans_high, TString option) {
  double statError = GetTransmissionStatisticalErrors(larCount, larBkg, 
	                                 garCount, garBkg, 
                                   larQbeam, garQbeam);
  
  std::vector<double> sysErrors = GetTransmissionSystematicErrors(larCount, larBkg, larBkg_high, larBkg_low,
	                                 garCount, garBkg, garBkg_high, garBkg_low,
                                   larQbeam, garQbeam, 
                                   trans, trans_low, trans_high, option);
  
  double sysError_minus = sysErrors.at(0); 
  double sysError_plus = sysErrors.at(1); 
  //std::vector<double> totalErrors = {sysError_minus, sysError_plus};
  std::vector<double> totalErrors = {sqrt(TMath::Power(statError, 2) + TMath::Power(sysError_minus, 2)), sqrt(TMath::Power(statError, 2) + TMath::Power(sysError_plus, 2))};
  return totalErrors;
}

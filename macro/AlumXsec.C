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

//background raio
double alpha = 1.0;

// Parameters
double n_Alum; // effective aluminium density
double tofoffset = 0;
double flightPath = 0;
TGraph* grENDF = 0; // ENDF aluminium cross-section
TGraph* grENDF_conv = 0; // Convoluted ENDF aluminium cross-section
TGraph* grWinters = 0; // Winters' aluminium cross-section measurement
TFile* fAlumInput = 0;
TFile* fGArInput = 0;
TFile* fOutput = 0;

// qbeam 
double qbeamtot_alum = 0;
double qbeamtot_gar = 0;
TH1D * hQbeam = new TH1D("qbeam","qbeam", 2, 0, 2);

// Backgrounds
TGraph * gralumbkgCount = 0;
TGraph * gralumbkgCount_high = 0;
TGraph * gralumbkgCount_low = 0;
TGraph * grgarbkgCount = 0;
TGraph * grgarbkgCount_high = 0;
TGraph * grgarbkgCount_low = 0;
TGraph * grgarbkgCount_tof	=0;
TH1D *hEneLogBin_Alum_bkg = 0;
TH1D *hEneLogBin_Alum_bkg_high = 0;
TH1D *hEneLogBin_Alum_bkg_low = 0;
TH1D *hEneLogBin_GAr_bkg = 0;
TH1D *hEneLogBin_GAr_bkg_high = 0;
TH1D *hEneLogBin_GAr_bkg_low = 0;

// Jingbo's bkg model
TGraph *grgarbkgDensity = 0;
double e[2];
double sigma[2];
TGraph* g_bkg_arboil;
TGraph* g_bkg_arboil_up;
TGraph* g_bkg_arboil_low;

// TOF spectra
TH1D *hTof_Alum = 0;
TH1D *hTof_GAr = 0;

// Transmission VS TOF (linear bin)
TH1D* hTrans_vs_tof = 0; // with background
TH1D* hTrans_vs_tof_no_bkg = 0; // without background

// Cross section VS TOF (linear bin)
TH1D *hXsec_vs_tof = 0;
TH1D *hXsec_vs_tof_no_bkg = 0;
TGraphAsymmErrors *grXsec_vs_tof = 0;
TGraphAsymmErrors *grXsec_vs_tof_no_bkg = 0;
TGraphAsymmErrors *grXsec_vs_energy = 0;
TGraphAsymmErrors *grXsec_vs_energy_no_bkg = 0; 
TGraphAsymmErrors *grXsec_vs_energy_from_tof_no_bkg = 0;

// Energy spectra 
TH1D *hEneLinearBin_Alum = 0;
TH1D *hEneLinearBin_GAr = 0;
TH1D *hEneLogBin_Alum = 0;
TH1D *hEneLogBin_GAr = 0;
TH1D *hEneLinearBin_Alum_no_bkg = 0;
TH1D *hEneLinearBin_GAr_no_bkg = 0;
TH1D *hEneLogBin_Alum_no_bkg = 0;
TH1D *hEneLogBin_GAr_no_bkg = 0;

// Cross-section VS energy
TH1D* hTrans_vs_e_linearbin = 0;
TH1D* hTrans_vs_e_logbin = 0;
TH1D* hTrans_vs_e_logbin_no_bkg = 0;

TGraphAsymmErrors* grXsec_vs_e_linearbin = 0;
TGraphAsymmErrors* grXsec_vs_e_linearbin_no_bkg = 0;
TH1D* hXsec_vs_e_logbin = 0;
TH1D* hXsec_vs_e_logbin_no_bkg = 0;
TGraphAsymmErrors* grXsec_vs_e_logbin = 0;
TGraphAsymmErrors* grXsec_vs_e_logbin_no_bkg = 0;

// Functions
void MergeFiles();
void LoadParameters();
void GetBackgrounds();
void Analyze();
void Draw(); 
double chi2();
std::vector<double> GetStatisticalErrors(double alumCount, double alumBkg, double alumBkg_high, double alumBkg_low,
	                                 double garCount, double garBkg, double garBkg_high, double garBkg_low,
                                   double alumQbeam, double garQbeam);
std::vector<double> GetTotalErrors(double alumCount, double alumBkg, double alumBkg_high, double alumBkg_low,
	                                 double garCount, double garBkg, double garBkg_high, double garBkg_low,
                                   double alumQbeam, double garQbeam, 
                                   double xsec);
//void GenerateBackground(TH1D* hBkg_density);

//------------------------------------------------------------------------------
// Main function
void AlumXsec() {
	
	// set styles
	SetAtlasStyle();
	
	fOutput = new TFile("../stage2_result/AluminiumCrossSection.root", "recreate");
	
	// Merge files
	MergeFiles();
	fOutput->cd();
	hQbeam->Write();
	
	// Open files
	fAlumInput = new TFile("../stage1_processed/MergedAluminium.root", "read");
	fGArInput = new TFile("../stage1_processed/MergedGaseousAluminium.root", "read");
	
	
	// Load Parameters
	LoadParameters();

	// Calculate aluminium cross-section
	Analyze();
	
	// Make aluminium plots
	Draw();
	
//	GenerateBackground(hEneLogBin_Alum_bkg);
	
//	// Close files
//  fAlumInput->Close();
//  fGArInput->Close();
//  fOutput->Close();
	
}

void MergeFiles() {
	
	// ========== Merge aluminium files ================
	TString MergedAlumFileName = "../stage1_processed/MergedAluminium.root";	
	TFile alumcheck(MergedAlumFileName);
	if(!alumcheck.IsZombie()) gSystem->Exec(Form("rm %s", MergedAlumFileName.Data()));	
	std::vector<int> AlumRunNos = Parameters::Instance()->GetAlumRuns();
	std::vector<int> GArRunNos = Parameters::Instance()->GetAlumGArRuns();
	TString s = "";
	for(int i=0; i<AlumRunNos.size(); i++) {
		TString thisfile = Form("../stage1_processed/Run_%d_output_L1.root", AlumRunNos.at(i));
		TFile f(thisfile);
	  if(f.IsZombie()) {
	  	cout<<"Error: File "<<thisfile<<" not found!"<<endl;
      continue;
    }
    double qbeam_alum = ((TH1I*)f.Get("Alum_hQbeamTot"))->GetBinContent(1)*1.0/1e3; // scaled down by 1e3
    cout<<"Run "<<AlumRunNos.at(i)<<", qbeam_alum/1000 = "<<qbeam_alum<<endl;
	  qbeamtot_alum += qbeam_alum;
	  s = s + " " + thisfile;	
	}
	cout<<s.Data()<<endl;
	cout<<"Total aluminium qbeam/1000 =  "<<qbeamtot_alum<<endl;
	hQbeam->SetBinContent(1, qbeamtot_alum*1e3);
	gSystem->Exec(Form("hadd %s %s", MergedAlumFileName.Data(), s.Data()));
	
	// ========== Merge gaseous aluminium files ================
	
	TString MergedGArFileName = "../stage1_processed/MergedGaseousAluminium.root";	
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
	  double qbeam_gar = ((TH1I*)f.Get("GAr_hQbeamTot"))->GetBinContent(1)*1.0/1e3; // scaled down by 1e3
    cout<<"Run "<<GArRunNos.at(i)<<", qbeam_gar/1000 = "<<qbeam_gar<<endl;
	  qbeamtot_gar += qbeam_gar;
	  s = s + " " + thisfile;	
	}
	cout<<s.Data()<<endl;
	cout<<"Total gaseour aluminium qbeam/1000 =  "<<qbeamtot_gar<<endl;
	hQbeam->SetBinContent(2, qbeamtot_gar*1e3);
	gSystem->Exec(Form("hadd %s %s", MergedGArFileName.Data(), s.Data()));
	
}

void LoadParameters() {
	//////////////////////////// Get cross-sections //////////////////////////////////////
  n_Alum = Parameters::Instance()->GetColumnDensity("Aluminium"); 	
  flightPath = Parameters::GetFlightPath();
	tofoffset = Parameters::GetTofOffset();
  grENDF = Parameters::Instance()->GetENDFAl6061();
  grENDF_conv = Parameters::Instance()->GetENDFAl6061_Convoluted();
  grWinters = Parameters::GetWintersXsec();  	
  	
  
 	
	/////////////////////////// Get TOF spectra from files ///////////////////////////////
  hTof_Alum = (TH1D*)fAlumInput->Get("Alum_tof_linearbin");
  hTof_GAr = (TH1D*)fGArInput->Get("GAr_tof_linearbin");
  //hTof_Alum->RebinX(2);
  //hTof_GAr->RebinX(2); 
  hTof_GAr->SetTitle("Time-of-Flight");
	hTof_GAr->GetXaxis()->SetTitle("Time-of-Flight [ns]");
  hTof_GAr->GetYaxis()->SetTitle("Count [/20ns]");
  hTof_Alum->SetTitle("Time-of-Flight");
  hTof_Alum->GetXaxis()->SetTitle("Time-of-Flight [ns]");
  hTof_Alum->GetYaxis()->SetTitle("Count [/20ns]");
  
  /////////////////////////// Tranmission VS TOF (linear bin) //////////////////////////
	hTrans_vs_tof = (TH1D*)hTof_Alum->Clone();
	hTrans_vs_tof->Reset();
	hTrans_vs_tof->SetNameTitle("Trans_vs_tof","Transmission VS TOF (linear bin)");
	hTrans_vs_tof->GetXaxis()->SetTitle("TOF [ns]");
	hTrans_vs_tof->GetYaxis()->SetTitle("Transmission");
	hTrans_vs_tof_no_bkg = (TH1D*)hTof_Alum->Clone();
	hTrans_vs_tof_no_bkg->Reset();
	hTrans_vs_tof_no_bkg->SetNameTitle("Trans_vs_tof_no_bkg","Transmission_no_bkg");
	hTrans_vs_tof_no_bkg->GetXaxis()->SetTitle("TOF [ns]");
	hTrans_vs_tof_no_bkg->GetYaxis()->SetTitle("Transmission");
	
	/////////////////////////// Cross-section VS TOF (linear bin) //////////////////////////
	hXsec_vs_tof = (TH1D*)hTof_Alum->Clone(); // with bkg
	hXsec_vs_tof->Reset();
	grXsec_vs_tof = new TGraphAsymmErrors();
	grXsec_vs_tof->SetName("xsec_vs_tof");
	grXsec_vs_tof->SetTitle("Cross-section");
	grXsec_vs_tof->GetXaxis()->SetTitle("TOF [ns]");
	grXsec_vs_tof->GetYaxis()->SetTitle("#sigma_{tot} [barn]");
	hXsec_vs_tof_no_bkg = (TH1D*)hTof_Alum->Clone(); // without bkg
	hXsec_vs_tof_no_bkg->Reset();
	grXsec_vs_tof_no_bkg = new TGraphAsymmErrors();
	grXsec_vs_tof_no_bkg->SetName("xsec_vs_tof_no_bkg");
	grXsec_vs_tof_no_bkg->SetTitle("Cross-section_vs_TOF_no_bkg");
	grXsec_vs_tof_no_bkg->GetXaxis()->SetTitle("TOF [ns]");
	grXsec_vs_tof_no_bkg->GetYaxis()->SetTitle("#sigma_{tot} [barn]");  
	
	/////////////////////////// Cross-section VS Energy (converted from TOF) //////////////////////////
	grXsec_vs_energy = new TGraphAsymmErrors();
	grXsec_vs_energy->SetName("xsec_vs_energy_from_tof");
	grXsec_vs_energy->SetTitle("Cross-section_vs_energy_from_tof");
	grXsec_vs_energy->GetXaxis()->SetTitle("Energy [eV]");
	grXsec_vs_energy->GetYaxis()->SetTitle("#sigma_{tot} [barn]");
	grXsec_vs_energy_no_bkg = new TGraphAsymmErrors();
	grXsec_vs_energy_no_bkg->SetName("xsec_vs_energy_from_tof_no_bkg");
	grXsec_vs_energy_no_bkg->SetTitle("Cross-section_vs_energy_from_tof_no_bkg");
	grXsec_vs_energy_no_bkg->GetXaxis()->SetTitle("Energy [eV]");
	grXsec_vs_energy_no_bkg->GetYaxis()->SetTitle("#sigma_{tot} [barn]");
	
	////////////////////////// Get energy histograms from files  ////////////////////////////
  hEneLinearBin_Alum = (TH1D*)fAlumInput->Get("Alum_energy_linearbin");
  hEneLinearBin_GAr = (TH1D*)fGArInput->Get("GAr_energy_linearbin");
  hEneLogBin_Alum = (TH1D*)fAlumInput->Get("Alum_energy_logbin");
  hEneLogBin_GAr = (TH1D*)fGArInput->Get("GAr_energy_logbin");
  hEneLogBin_Alum->RebinX(2);
  hEneLogBin_GAr->RebinX(2);
  hEneLinearBin_Alum->SetNameTitle("Alum_energy_linearbin", "Energy (linear bin)");      
  hEneLinearBin_Alum->GetXaxis()->SetTitle("Energy [eV]");
  hEneLinearBin_Alum->GetYaxis()->SetTitle("Count [/2KeV]");
  hEneLinearBin_GAr->SetNameTitle("GAr_energy_linearbin", "Energy (linear bin)");  
  hEneLinearBin_GAr->GetXaxis()->SetTitle("Energy [eV]");
  hEneLinearBin_GAr->GetYaxis()->SetTitle("Count [/2KeV]");
  hEneLogBin_Alum->SetNameTitle("Alum_energy_logbin", "Energy (log bin)");      
  hEneLogBin_Alum->GetXaxis()->SetTitle("Energy [eV]");
  hEneLogBin_Alum->GetYaxis()->SetTitle("Count [/bin]");
  hEneLogBin_GAr->SetNameTitle("GAr_energy_logbin", "Energy (log bin)");  
  hEneLogBin_GAr->GetXaxis()->SetTitle("Energy [eV]");
  hEneLogBin_GAr->GetYaxis()->SetTitle("Count [/bin]");
  
  
  ////////////////////////// Book background histograms ///////////////////////////////////
  hEneLinearBin_Alum_no_bkg = (TH1D*)hEneLinearBin_Alum->Clone(); hEneLinearBin_Alum_no_bkg->Reset();
  hEneLinearBin_Alum_no_bkg->SetNameTitle("Alum_no_bkg_linearbin", "Alum_no_bkg_linearbin");
  hEneLinearBin_GAr_no_bkg = (TH1D*)hEneLinearBin_Alum->Clone(); hEneLinearBin_GAr_no_bkg->Reset();
  hEneLinearBin_GAr_no_bkg->SetNameTitle("GAr_no_bkg_linearbin", "GAr_no_bkg_linearbin");
  hEneLogBin_Alum_no_bkg = (TH1D*)hEneLogBin_Alum->Clone(); hEneLogBin_Alum_no_bkg->Reset();
  hEneLogBin_Alum_no_bkg->SetNameTitle("Alum_no_bkg_logbin", "Alum_no_bkg_logbin");
  hEneLogBin_GAr_no_bkg = (TH1D*)hEneLogBin_Alum->Clone(); hEneLogBin_GAr_no_bkg->Reset();
  hEneLogBin_GAr_no_bkg->SetNameTitle("GAr_no_bkg_logbin", "GAr_no_bkg_logbin");
  hEneLogBin_Alum_bkg = (TH1D*)hEneLogBin_Alum->Clone(); hEneLogBin_Alum_bkg->Reset();
  hEneLogBin_Alum_bkg->SetNameTitle("Alum_bkg_logbin", "Alum_bkg_logbin");
  hEneLogBin_GAr_bkg = (TH1D*)hEneLogBin_Alum->Clone(); hEneLogBin_GAr_no_bkg->Reset();
  hEneLogBin_GAr_bkg->SetNameTitle("GAr_bkg_logbin", "GAr_bkg_logbin");
  
  
  ////////////////////////// Tranmission vs energy ///////////////////////////////////////
	hTrans_vs_e_linearbin = (TH1D*)hEneLinearBin_Alum->Clone();
	hTrans_vs_e_linearbin->Reset();
	hTrans_vs_e_linearbin->SetNameTitle("Trans_vs_e_linearbin","Transmission(linear bin)");
	hTrans_vs_e_linearbin->GetXaxis()->SetTitle("Energy [eV]");
	hTrans_vs_e_linearbin->GetYaxis()->SetTitle("Transmission");
	hTrans_vs_e_logbin = (TH1D*)hEneLogBin_Alum->Clone();
	hTrans_vs_e_logbin->Reset();
	hTrans_vs_e_logbin->SetNameTitle("Trans_vs_e_logbin","Transmission(log bin)");
	hTrans_vs_e_logbin->GetXaxis()->SetTitle("Energy [eV]");
	hTrans_vs_e_logbin->GetYaxis()->SetTitle("Transmission");
	hTrans_vs_e_logbin_no_bkg = (TH1D*)hEneLogBin_Alum->Clone();
	hTrans_vs_e_logbin_no_bkg->Reset();
	hTrans_vs_e_logbin_no_bkg->SetNameTitle("Trans_vs_e_logbin_no_bkg","Transmission(log bin)");
	hTrans_vs_e_logbin_no_bkg->GetXaxis()->SetTitle("Energy [eV]");
	hTrans_vs_e_logbin_no_bkg->GetYaxis()->SetTitle("Transmission");
	
	/////////////////////////// Cross-section vs energy ///////////////////////////////////		
	//hXsec_vs_e_linearbin = (TH1D*)hEneLinearBin_Alum->Clone();
	//hXsec_vs_e_linearbin->Reset();
	grXsec_vs_e_linearbin = new TGraphAsymmErrors();  
	grXsec_vs_e_linearbin->SetName("xsec_vs_e_linearbin"); 
	grXsec_vs_e_linearbin->SetTitle("Cross-section (linear bin)");          
	grXsec_vs_e_linearbin->GetXaxis()->SetTitle("Energy [eV]");
	grXsec_vs_e_linearbin->GetYaxis()->SetTitle("#sigma_{tot} [barn]");   
	//grXsec_vs_e_linearbin_no_bkg = (TH1D*)hEneLinearBin_Alum->Clone();
	//grXsec_vs_e_linearbin_no_bkg->Reset();
	grXsec_vs_e_linearbin_no_bkg = new TGraphAsymmErrors();
	grXsec_vs_e_linearbin_no_bkg->SetName("xsec_vs_e_linearbin_no_bkg"); 
	grXsec_vs_e_linearbin_no_bkg->SetTitle("Cross-section (linear bin)");
	grXsec_vs_e_linearbin_no_bkg->GetXaxis()->SetTitle("Energy [eV]");
	grXsec_vs_e_linearbin_no_bkg->GetYaxis()->SetTitle("#sigma_{tot} [barn]");  
	hXsec_vs_e_logbin = (TH1D*)hEneLogBin_Alum->Clone();
	hXsec_vs_e_logbin->Reset();
	hXsec_vs_e_logbin->SetNameTitle("xsec_vs_e_logbin","Cross-section (log bin)");
	hXsec_vs_e_logbin->GetXaxis()->SetTitle("Energy [eV]");
	hXsec_vs_e_logbin->GetYaxis()->SetTitle("#sigma_{tot} [barn]");
	hXsec_vs_e_logbin_no_bkg = (TH1D*)hEneLogBin_Alum->Clone();
	hXsec_vs_e_logbin_no_bkg->Reset();
	hXsec_vs_e_logbin_no_bkg->SetNameTitle("xsec_vs_e_logbin_no_bkg","Cross-section after bkg subtraction (log bin)");
	hXsec_vs_e_logbin_no_bkg->GetXaxis()->SetTitle("Energy [eV]");
	hXsec_vs_e_logbin_no_bkg->GetYaxis()->SetTitle("#sigma_{tot} [barn]");
//	grXsec_vs_e_logbin = new TGraphAsymmErrors();  
//	grXsec_vs_e_logbin->SetName("xsec_vs_e_logbin"); 
//	grXsec_vs_e_logbin->SetTitle("Cross-section (linear bin)");          
//	grXsec_vs_e_logbin->GetXaxis()->SetTitle("Energy [eV]");
//	grXsec_vs_e_logbin->GetYaxis()->SetTitle("#sigma_{tot} [barn]");   

//	grXsec_vs_e_logbin_no_bkg = new TGraphAsymmErrors();
//	grXsec_vs_e_logbin_no_bkg->SetName("xsec_vs_e_logbin_no_bkg"); 
//	grXsec_vs_e_logbin_no_bkg->SetTitle("Cross-section (linear bin)");
//	grXsec_vs_e_logbin_no_bkg->GetXaxis()->SetTitle("Energy [eV]");
//	grXsec_vs_e_logbin_no_bkg->GetYaxis()->SetTitle("#sigma_{tot} [barn]");  
	
	//////////////////////////// Get backgrounds from files /////////////////////////////////
//  TFile* fAlum_bkg = new TFile("../Background/bkg_arboil.root", "read");  
//  TFile* fGAr_bkg = new TFile("../Background/bkg_arboil.root", "read");  
//  gralumbkgCount = (TGraph*)fAlum_bkg->Get("g_bkg_arboil");
//  gralumbkgCount_high = (TGraph*)fAlum_bkg->Get("g_bkg_arboil_up");
//  gralumbkgCount_low = (TGraph*)fAlum_bkg->Get("g_bkg_arboil_low");
//  grgarbkgCount = (TGraph*)fGAr_bkg->Get("g_bkg_arboil");
//  grgarbkgCount_high = (TGraph*)fGAr_bkg->Get("g_bkg_arboil_up");
//  grgarbkgCount_low = (TGraph*)fGAr_bkg->Get("g_bkg_arboil_low");	
  
  TFile* fAlum_bkg = new TFile("../Background/ARTIE_Background_GAr_flat.root", "read");  
  TFile* fGAr_bkg = new TFile("../Background/ARTIE_Background_GAr_flat.root", "read");  
  gralumbkgCount = (TGraph*)fAlum_bkg->Get("grint_E");
  gralumbkgCount_high = (TGraph*)fAlum_bkg->Get("grint_E_up");
  gralumbkgCount_low = (TGraph*)fAlum_bkg->Get("grint_E_low");
  grgarbkgCount = (TGraph*)fGAr_bkg->Get("grint_E");
  grgarbkgCount_high = (TGraph*)fGAr_bkg->Get("grint_E_up");
  grgarbkgCount_low = (TGraph*)fGAr_bkg->Get("grint_E_low");	
  
  
  // scale backgrounds
  double scale = 1.0;
  for (int i=0;i<grgarbkgCount->GetN();i++) {
  	grgarbkgCount->SetPointY(i, grgarbkgCount->GetPointY(i)*scale);
  }
  
  // get background in TOF domain
  // background estimate using alum for qbeam = 1.18e9
  double alpha = 1.0;
  double Tm, Treal, Cout, Bout;
	grgarbkgCount_tof = new TGraph();
	// 35 keV 15 us
	Tm = 0.157;
	Treal = 0.007;
	Cout = 554;
	Bout = (Tm-Treal)/(alpha-Treal)*Cout;
	grgarbkgCount_tof->SetPoint(0,15000, Bout);
	// 88 keV 24 us
	Tm = 0.114;
	Treal = 0.05;
	Cout = 171;
	Bout = (Tm-Treal)/(alpha-Treal)*Cout;
	grgarbkgCount_tof->SetPoint(1,24000, Bout); 
}
	
	
void Analyze() {
	double tof, energy, binwidth;
	double alumCount, garCount, alumError, garError;
	double alumCount_no_bkg, alumCount_no_bkg_Error, garCount_no_bkg, garCount_no_bkg_Error;
	double transCoeff, transCoeffError;
	double alumbkgCount, alumbkgCount_high, alumbkgCount_low, garbkgCount, garbkgCount_high, garbkgCount_low;
	double alumbkgCountError_high, alumbkgCountError_low, garbkgCountError_high, garbkgCountError_low;
  double xsec, xsecStatError, xsecError_high, xsecError_low, xsecSysError_high, xsecSysError_low;
  double transCoeff_conv, transCoeff_endf;
  double xsec_conv, xsec_endf; 
	
		   
  // loop over linear TOF bins (before background subtraction)
  for(int i=0; i<= hTof_Alum->GetNbinsX(); i++) {
  	tof = hTof_Alum->GetBinCenter(i+1);
    transCoeff = 1.;
    xsec = 9999;
    alumError = 0, garError = 0, xsecStatError = 0;
    alumCount = hTof_Alum->GetBinContent(i+1);
    garCount = hTof_GAr->GetBinContent(i+1);   
    alumError = TMath::Sqrt(alumCount)/alumCount;
    garError = TMath::Sqrt(garCount)/garCount;
    transCoeffError = sqrt(pow(alumError, 2) + pow(garError, 2)); 
    xsecStatError = (1./n_Alum)*transCoeffError;     
    if(garCount>0.) {
    	transCoeff = alumCount*1.0/garCount*(qbeamtot_gar*1.0/qbeamtot_alum);
      hTrans_vs_tof->SetBinContent(i+1, transCoeff);
      hTrans_vs_tof->SetBinError(i+1, transCoeffError);
    }
    if(transCoeff>0.02) {
      xsec = -1.0*log(transCoeff)/n_Alum; 
    }
    else xsec = 9999;
    if(tof<1e7 && xsec>0 && xsec!=9999) {
    	grXsec_vs_tof->SetPoint(i, tof, xsec);	
    	grXsec_vs_tof->SetPointError(i, 0, 0, xsecStatError, xsecStatError);
    }	
    hXsec_vs_tof->SetBinContent(i+1,xsec);
    hXsec_vs_tof->SetBinError(i+1, xsecStatError);
    
  }
  fOutput->cd(); hTrans_vs_tof->Write(); grXsec_vs_tof->Write();
  
  // loop over linear TOF bins (after simple backkground subtraction)
  for(int i=0; i<=hTof_Alum->GetNbinsX(); i++) {
  	tof = hTof_Alum->GetBinCenter(i+1);
    transCoeff = 1.;
    xsec = 9999;
    alumError = 0, garError = 0, xsecStatError = 0;
    alumbkgCount = 0;
    garbkgCount = grgarbkgCount_tof->Eval(tof)/1.18e9*qbeamtot_gar*1e3; 
    alumCount = hTof_Alum->GetBinContent(i+1);
    garCount = hTof_GAr->GetBinContent(i+1) -  garbkgCount; 
    
    alumError = TMath::Sqrt(alumCount)/alumCount;
    garError = TMath::Sqrt(garCount)/garCount;
    transCoeffError = sqrt(pow(alumError, 2) + pow(garError, 2)); 
    xsecStatError = (1./n_Alum)*transCoeffError;
    
    if(garCount>0.) {
    	transCoeff = alumCount*1.0/garCount*(qbeamtot_gar*1.0/qbeamtot_alum);
      hTrans_vs_tof_no_bkg->SetBinContent(i+1, transCoeff);
      hTrans_vs_tof_no_bkg->SetBinError(i+1, transCoeffError);
    }
    if(transCoeff>0.02) {
      xsec = -1.0*log(transCoeff)/n_Alum; 
    }
    else xsec = 9999;
    
    if(tof<1e7 && xsec>0 && xsec!=9999) {
    	xsecError_high = sqrt(pow(xsecStatError, 2) + pow(xsec*0.01, 2) + pow(xsec*0.012, 2) + pow(xsec*0.009, 2) + pow(xsec*0.004, 2));
      xsecError_low = sqrt(pow(xsecStatError, 2) + pow(xsec*0.01, 2) + pow(xsec*0.012, 2) + pow(xsec*0.009, 2) + pow(xsec*0.004, 2) + pow(xsec*0.038, 2));
    	grXsec_vs_tof_no_bkg->SetPoint(i, tof, xsec);
    	grXsec_vs_tof_no_bkg->SetPointError(i, 0, 0, xsecError_high, xsecError_low);
    }	
    
    hXsec_vs_tof_no_bkg->SetBinContent(i+1,xsec);
    hXsec_vs_tof_no_bkg->SetBinError(i+1, xsecStatError);
  }
  fOutput->cd(); hTrans_vs_tof_no_bkg->Write(); grXsec_vs_tof_no_bkg->Write();
  
  // Convert TOF bins to Energy (after simple background subtraction)
  grXsec_vs_energy_from_tof_no_bkg = new TGraphAsymmErrors();
  for(int i=0;i<hXsec_vs_tof->GetNbinsX();i++) {
  	tof = hXsec_vs_tof->GetBinCenter(i+1)*1e-3;
  	energy = Parameters::GetEnergyFromTOF(flightPath, tof, tofoffset)*1000;
  	xsec = hXsec_vs_tof_no_bkg->GetBinContent(i+1);
  	xsecStatError = hXsec_vs_tof_no_bkg->GetBinError(i+1);
  	xsecError_high = sqrt(pow(xsecStatError, 2) + pow(xsec*0.01, 2) + pow(xsec*0.012, 2) + pow(xsec*0.009, 2) + pow(xsec*0.004, 2));
    xsecError_low = sqrt(pow(xsecStatError, 2) + pow(xsec*0.01, 2) + pow(xsec*0.012, 2) + pow(xsec*0.009, 2) + pow(xsec*0.004, 2) + pow(xsec*0.038, 2));
    grXsec_vs_energy_from_tof_no_bkg->SetPoint(i, energy, xsec);	    
    grXsec_vs_energy_from_tof_no_bkg->SetPointError(i, 0, 0, xsecError_low, xsecError_high); 
  }
//  for(int i=0;i<grXsec_vs_tof_no_bkg->GetN();i++) {
//  	tof = grXsec_vs_tof_no_bkg->GetPointX(i)*1e-3;
//  	energy = Parameters::GetEnergyFromTOF(flightPath, tof, tofoffset)*1000;
//  	xsec = hXsec_vs_tof_no_bkg->GetBinContent(i);
//  	xsecError_low = grXsec_vs_tof_no_bkg->GetErrorYlow(i);
//    xsecError_high = grXsec_vs_tof_no_bkg->GetErrorYhigh(i);
//    grXsec_vs_energy_no_bkg->SetPoint(i, energy, xsec);	    
//    grXsec_vs_energy_no_bkg->SetPointError(i, 0, 0, xsecError_low, xsecError_high); 
//  }
  fOutput->cd(); grXsec_vs_energy_from_tof_no_bkg->Write(); grXsec_vs_energy_from_tof_no_bkg->Write();
  
  // loop over linear energy bins (after full background subtraction)
  for(int i=0; i<hEneLinearBin_GAr->GetNbinsX(); i++) {
  	energy = hEneLinearBin_GAr->GetBinCenter(i+1);
  	if(energy<10000 || energy> 100000) continue;
  	binwidth = hEneLinearBin_GAr->GetBinWidth(i+1);
  	transCoeff = 1.;
  	xsec = 9999;
  	alumError = 0, garError = 0, xsecStatError = 0;
  	alumCount = hEneLinearBin_Alum->GetBinContent(i+1);
    garCount = hEneLinearBin_GAr->GetBinContent(i+1);   
    alumError = TMath::Sqrt(alumCount)/alumCount;
    garError = TMath::Sqrt(garCount)/garCount;
    transCoeffError = sqrt(pow(alumError, 2) + pow(garError, 2)); 
    xsecStatError = (1./n_Alum)*transCoeffError;       
    
    binwidth = hEneLinearBin_GAr->GetBinWidth(i+1);
//  	alumbkgCount = gralumbkgCount->Eval(energy) * binwidth * qbeamtot_alum*1e3;
//  	garbkgCount = grgarbkgCount->Eval(energy) * binwidth * qbeamtot_gar*1e3;
  	alumbkgCount = 0;
  	garbkgCount = 0;
  	if(garbkgCount<0) garbkgCount = 0; 
  	alumCount_no_bkg = alumCount - alumbkgCount;
  	garCount_no_bkg = garCount - garbkgCount;	 
  	
  	hEneLinearBin_Alum_no_bkg->SetBinContent(i+1, alumCount_no_bkg);
  	hEneLinearBin_GAr_no_bkg->SetBinContent(i+1, garCount_no_bkg);
  	
    if(garCount_no_bkg>0.) {
    	transCoeff = alumCount_no_bkg*1.0/garCount_no_bkg*(qbeamtot_gar*1.0/qbeamtot_alum);
      hTrans_vs_e_linearbin->SetBinContent(i+1, transCoeff);
      hTrans_vs_e_linearbin->SetBinError(i+1, transCoeffError);
      xsec = (-1.0*log(transCoeff))/n_Alum; 
    }
    if(xsec!=9999){
      grXsec_vs_e_linearbin_no_bkg->SetPoint(i+1, energy, xsec);    
      grXsec_vs_e_linearbin_no_bkg->SetPointError(i+1, binwidth/2, binwidth/2, xsecStatError, xsecStatError); 
    }
    
    
      
  } 
  fOutput->cd(); 
  hTrans_vs_e_linearbin->Write();
  grXsec_vs_e_linearbin_no_bkg->Write();
  hEneLinearBin_Alum_no_bkg->Write();
  hEneLinearBin_GAr_no_bkg->Write();
  
  // loop over log energy bins (before background subtraction)
  for(int i=0; i<hXsec_vs_e_logbin->GetNbinsX(); i++) { 	  	
  	energy = hXsec_vs_e_logbin->GetBinCenter(i+1);
  	transCoeff = 1.;
  	xsec = 9999;
  	alumCount = hEneLogBin_Alum->GetBinContent(i+1);
    garCount = hEneLogBin_GAr->GetBinContent(i+1); 
    alumError = TMath::Sqrt(alumCount)/alumCount;
    garError = TMath::Sqrt(garCount)/garCount;
    transCoeffError = sqrt(pow(alumError, 2) + pow(garError, 2)); 
    xsecStatError = (1./n_Alum)*transCoeffError;     	  
       
    if(garCount>0.) {
    	transCoeff = alumCount*1.0/garCount*(qbeamtot_gar*1.0/qbeamtot_alum);
      hTrans_vs_e_logbin->SetBinContent(i+1, transCoeff);
      hTrans_vs_e_logbin->SetBinError(i+1, transCoeffError);
    }
    if(transCoeff>0.02) {
      xsec = (-1.0*log(transCoeff))/n_Alum; 
    }
    else xsec = 9999;
    hXsec_vs_e_logbin->SetBinContent(i+1, xsec);
    hXsec_vs_e_logbin->SetBinError(i+1, xsecStatError);
  }
  fOutput->cd();
  hTrans_vs_e_logbin->Write();
  hXsec_vs_e_logbin->Write();
  
  // loop over log energy bins （after background subtraction）
  std::vector<double> vec_energy;
  std::vector<double> vec_energy_error_high;
  std::vector<double> vec_energy_error_low;
  std::vector<double> vec_xsection;
  std::vector<double> vec_xsec_error_low;
  std::vector<double> vec_xsec_error_high;
  std::vector<double> vec_garbkg_density;
  
  for(int i=0; i<hXsec_vs_e_logbin_no_bkg->GetNbinsX(); i++) { 	 
    energy = hXsec_vs_e_logbin_no_bkg->GetBinCenter(i+1);
  	transCoeff = 0.;
  	xsec = 0;
  	alumCount = hEneLogBin_Alum->GetBinContent(i+1)/qbeamtot_alum*qbeamtot_gar;
    garCount = hEneLogBin_GAr->GetBinContent(i+1); 
    //alumError = TMath::Sqrt(alumCount)/alumCount;
    //garError = TMath::Sqrt(garCount)/garCount;
    //transCoeffError = sqrt(pow(alumError, 2) + pow(garError, 2)); 
    //xsecStatError = (1./n_Alum)*transCoeffError;    
    
    binwidth = hXsec_vs_e_logbin_no_bkg->GetBinWidth(i+1);
    //luca's background model
  	alumbkgCount = gralumbkgCount->Eval(energy) * binwidth * (qbeamtot_gar*1e3);
  	alumbkgCount_low = gralumbkgCount_low->Eval(energy) * binwidth * (qbeamtot_gar*1e3);
  	alumbkgCount_high = gralumbkgCount_high->Eval(energy) * binwidth * (qbeamtot_gar*1e3);
  	garbkgCount = grgarbkgCount->Eval(energy) * binwidth * (qbeamtot_gar*1e3); 	
  	garbkgCount_low = grgarbkgCount_low->Eval(energy) * binwidth * (qbeamtot_gar*1e3);
  	garbkgCount_high = grgarbkgCount_high->Eval(energy) * binwidth * (qbeamtot_gar*1e3);

  	
////  	//Jingbo's bkg model
//  	xsec_conv = grENDF_conv->Eval(energy);
//  	xsec_endf = grENDF->Eval(energy);
//  	transCoeff_conv = exp(-1.0*n_Alum*xsec_conv);
//  	transCoeff_endf = exp(-1.0*n_Alum*xsec_endf);
//  	if(energy>1e4 && energy<1e6) garbkgCount = (alumCount-(transCoeff_conv*garCount))/(alpha-transCoeff_conv);
//  	else garbkgCount = (alumCount-(transCoeff_endf*garCount))/(alpha-transCoeff_endf);
//  	//garbkgCount = (alumCount-(transCoeff_conv*garCount))/(transCoeff_endf-transCoeff_conv);
//  	garbkgCount = TMath::Max(0., garbkgCount);
//  	//garbkgCount = 0;
//  	alumbkgCount = alpha*garbkgCount; 	
//  	alumbkgCount_low = alumbkgCount-sqrt(alumbkgCount);
//  	alumbkgCount_high = alumbkgCount+sqrt(alumbkgCount);
//  	garbkgCount_low = garbkgCount-sqrt(garbkgCount);
//  	garbkgCount_high = garbkgCount+sqrt(garbkgCount);
  	
  	if(garbkgCount<0) garbkgCount = 0; 
  	if(alumbkgCount<0) alumbkgCount = 0; 
  	alumCount_no_bkg = alumCount - alumbkgCount;
  	garCount_no_bkg = garCount - garbkgCount;		
  	//cout<<energy<<", "<<alumCount<<", "<<alumbkgCount<<", "<<garCount<<", "<<garbkgCount<<endl; 
  	hEneLogBin_Alum_no_bkg->SetBinContent(i+1, alumCount_no_bkg);  
    hEneLogBin_GAr_no_bkg->SetBinContent(i+1, garCount_no_bkg);  
    
 
    if(garCount_no_bkg>0.) {
    	transCoeff = alumCount_no_bkg*1.0/garCount_no_bkg;
      hTrans_vs_e_logbin_no_bkg->SetBinContent(i+1, transCoeff);
      hTrans_vs_e_logbin_no_bkg->SetBinError(i+1, transCoeffError);
    }
    if(transCoeff>0.0) {
      xsec = (-1.0*log(transCoeff))/n_Alum; 
      if(energy>30e3&&energy<90e3 && transCoeff<0.18) {
      	cout<<energy<<", "<<alumCount<<", "<<alumbkgCount<<", "<<garCount<<", "<<garbkgCount<<", "<<transCoeff<<", "<<transCoeff_conv<<", "<<xsec<<", "<<xsec_conv<<endl;
      	hEneLogBin_Alum_bkg->SetBinContent(i+1, alumbkgCount/(binwidth*qbeamtot_gar*1e3));  // nomalized to /(qbeamtot*eV)
        hEneLogBin_GAr_bkg->SetBinContent(i+1, garbkgCount/(binwidth*qbeamtot_gar*1e3));  // nomalized to /(qbeamtot*eV)
      }
    }
    else xsec = 9999.;
    // Get statistical Error
    std::vector<double> statErrors = GetStatisticalErrors(alumCount, alumbkgCount, alumbkgCount_low, alumbkgCount_high,
                                      garCount, garbkgCount, garbkgCount_low, garbkgCount_high,
  	                                  qbeamtot_alum*1e3, qbeamtot_gar*1e3);
    // Get total error
  	std::vector<double> totalErrors = GetTotalErrors(alumCount, alumbkgCount, alumbkgCount_low, alumbkgCount_high,
                                                     garCount, garbkgCount, garbkgCount_low, garbkgCount_high,
  	                                                 qbeamtot_alum*1e3, qbeamtot_gar*1e3,
  	                                                 xsec);
  	double xsecError_low = totalErrors.at(0);
  	double xsecError_high = totalErrors.at(1);
  	//cout<<xsec<<", "<<xsecError_low/xsec<<", "<<xsecError_high/xsec<<endl;
    hXsec_vs_e_logbin_no_bkg->SetBinContent(i+1, xsec);
    hXsec_vs_e_logbin_no_bkg->SetBinError(i+1, TMath::Max(statErrors.at(0), statErrors.at(1)));  //take the alumger error
    
    if(xsec<9999) {
      vec_energy.push_back(energy);
      vec_energy_error_low.push_back(binwidth*1.0/2);
      vec_energy_error_high.push_back(binwidth*1.0/2);
      vec_xsection.push_back(xsec);
      vec_xsec_error_low.push_back(totalErrors.at(0));
      vec_xsec_error_high.push_back(totalErrors.at(1));
    }
  }
  // convert to TGraphAsymmErrors
	grXsec_vs_e_logbin_no_bkg = new TGraphAsymmErrors(vec_energy.size()); 
	grXsec_vs_e_logbin_no_bkg->SetName("xsec_vs_e_logbin_no_bkg"); 
	grXsec_vs_e_logbin_no_bkg->SetTitle("Cross-section (linear bin)");
	grXsec_vs_e_logbin_no_bkg->GetXaxis()->SetTitle("E [eV]");
	grXsec_vs_e_logbin_no_bkg->GetYaxis()->SetTitle("#sigma_{tot} [barn]"); 
	for(int i=0; i<vec_energy.size(); i++) {
	  grXsec_vs_e_logbin_no_bkg->SetPoint(i, vec_energy.at(i), vec_xsection.at(i));		
	  grXsec_vs_e_logbin_no_bkg->SetPointError(i, 0, 0, vec_xsec_error_low.at(i), vec_xsec_error_high.at(i));
	}
	
  fOutput->cd(); 
  hEneLogBin_Alum_no_bkg->Write();
  hEneLogBin_GAr_no_bkg->Write();
  hEneLogBin_Alum_bkg->Write();
  hEneLogBin_GAr_bkg->Write();
  hTrans_vs_e_logbin_no_bkg->Write();
  hXsec_vs_e_logbin_no_bkg->Write();  
  grXsec_vs_e_logbin_no_bkg->Write();
  
   
}

void Draw() {
	
	TCanvas *c[20];
  TLegend *l[20];
  int ir= 0;
	
	/////////////////////////// Draw TOF spectra from files //////////////////////////
  
	ir++; //c1
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 600, 500);
  c[ir]->cd();	   c[ir]->SetLogx(); c[ir]->SetLogy();  
  hTof_GAr->SetLineColor(4);
  hTof_GAr->SetMarkerStyle(20);
  hTof_GAr->SetMarkerColor(4);  
  hTof_Alum->Scale(1.0*qbeamtot_gar/qbeamtot_alum);
  hTof_Alum->SetLineColor(2);
  hTof_Alum->SetMarkerStyle(20);
  hTof_Alum->SetMarkerColor(2);  
  hTof_GAr->Draw("HIST"); 
  hTof_Alum->Draw("HISTsame");
//  TF1* f = new TF1("f", "-0.008*(x-24000)+11.5", 15000, 24000);    
//  f->Draw("same"); 
	l[ir] = new TLegend(0.55,0.7,0.85,0.85);
  l[ir]->AddEntry(hTof_GAr,"GAr-fill","l");
  l[ir]->AddEntry(hTof_Alum,"Alum-fill","l");
  l[ir]->Draw("same");
  fOutput->cd(); c[ir]->Write();
  c[ir]->Print("../stage2_result/c1_TOF_spectra.png");
  hTof_GAr->Write();
  hTof_Alum->Write();
  
  /////////////////////////// Draw Tranmission VS TOF (linear bin) //////////////////////////

	ir++; //c2
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 600, 500);
  c[ir]->cd(); c[ir]->SetLogx();   
  hTrans_vs_tof->SetLineColor(4);
  hTrans_vs_tof->SetMarkerStyle(20);
  hTrans_vs_tof->SetMarkerColor(4);
  hTrans_vs_tof->GetYaxis()->SetRangeUser(0,1);
  hTrans_vs_tof->Draw("HIST");
  hTrans_vs_tof_no_bkg->SetLineColor(2);
  hTrans_vs_tof_no_bkg->SetMarkerStyle(20);
  hTrans_vs_tof_no_bkg->SetMarkerColor(2);
  hTrans_vs_tof_no_bkg->Draw("HISTsame");
  l[ir] = new TLegend(0.55,0.7,0.85,0.85);
  l[ir]->AddEntry(hTrans_vs_tof,"before bkg subtraction","l");
  l[ir]->AddEntry(hTrans_vs_tof_no_bkg,"after bkg subtraction","l");
  l[ir]->Draw("same");
  fOutput->cd(); c[ir]->Write();
  c[ir]->Print("../stage2_result/c2_Transmission_vs_TOF.png");
  
  /////////////////////////// Draw cross-section VS TOF (linear bin) //////////////////////////
  ir++; //c3
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 600, 500);
  c[ir]->cd(); c[ir]->SetLogx(); c[ir]->SetLogy();  
  grWinters->SetMarkerStyle(25);
  grXsec_vs_tof->SetTitle("Cross section VS TOF");
  grXsec_vs_tof->SetLineColor(4);
  grXsec_vs_tof->SetMarkerStyle(20);
  grXsec_vs_tof->SetMarkerColor(4);  
  //grXsec_vs_tof->GetXaxis()->SetRangeUser(0,1e7);
  //grXsec_vs_tof->GetYaxis()->SetRangeUser(0.01,10);
  grXsec_vs_tof->Draw("AP");
  grXsec_vs_tof_no_bkg->SetLineColor(2);
  grXsec_vs_tof_no_bkg->SetMarkerStyle(20);
  grXsec_vs_tof_no_bkg->SetMarkerColor(2);  
  grXsec_vs_tof_no_bkg->Draw("PEsame");
  l[ir] = new TLegend(0.55,0.7,0.85,0.85);
  l[ir]->AddEntry(grXsec_vs_tof,"Before bkg subtraction","l");
  l[ir]->AddEntry(grXsec_vs_tof_no_bkg,"After bkg subtraction","l");
  l[ir]->Draw("same");
  fOutput->cd(); c[ir]->Write();
  c[ir]->Print("../stage2_result/c3_Xsection_vs_TOF.png");
  
  
  ///////////////////////////// Draw energy spectra (log bin) ///////////////////////////////
  ir++;  //c4
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 600, 500);
  c[ir]->cd(); c[ir]->SetLogx(); c[ir]->SetLogy();   
	
  hEneLogBin_GAr->SetLineColor(4);
  hEneLogBin_GAr->Draw("hist");
  //hEneLogBin_Alum->Scale(1.0*qbeamtot_gar/qbeamtot_alum);  
  hEneLogBin_Alum->SetLineColor(2);
  hEneLogBin_Alum->Draw("histsame"); 
  hEneLogBin_GAr_bkg->SetLineColor(4);
  hEneLogBin_GAr_bkg->SetLineStyle(3);
  hEneLogBin_GAr_bkg->Draw("histsame");
  hEneLogBin_Alum_bkg->SetLineColor(2);
  hEneLogBin_Alum_bkg->SetLineStyle(3);
  //hEneLogBin_Alum_bkg->Scale(1.0*qbeamtot_gar/qbeamtot_alum);
  hEneLogBin_Alum_bkg->Draw("histsame");
  //hEneLogBin_Alum_no_bkg->Scale(1.0*qbeamtot_gar/qbeamtot_alum);  
  l[ir] = new TLegend(0.55,0.7,0.85,0.85);
  l[ir]->AddEntry(hEneLogBin_GAr,"GAr","l");
  l[ir]->AddEntry(hEneLogBin_Alum,"Alum","l");
  l[ir]->AddEntry(hEneLogBin_GAr_bkg,"GAr_bkg","l");
  l[ir]->AddEntry(hEneLogBin_Alum_bkg,"Alum_bkg","l");
  l[ir]->Draw("same");
  fOutput->cd(); c[ir]->Write();
  c[ir]->Print("../stage2_result/c4_Energy_Spectra.png");
  hEneLogBin_GAr->Write();
  hEneLogBin_Alum->Write();
 
  ////////////////////////// Draw tranmission vs energy (linear bin) ///////////////////////////////////////
	ir++; //c5
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 600, 500);
  c[ir]->cd(); c[ir]->SetLogx();
  hTrans_vs_e_linearbin->SetLineColor(4);
  hTrans_vs_e_linearbin->SetMarkerStyle(20);
  hTrans_vs_e_linearbin->SetMarkerColor(4);
  hTrans_vs_e_linearbin->Draw("hist");
  fOutput->cd(); c[ir]->Write();
  
	////////////////////////// Draw transmission vs energy, logbin //////////////////////////////////////////
	ir++; //c6
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 600, 500);
  c[ir]->cd();
  hTrans_vs_e_logbin->SetLineColor(4);
  hTrans_vs_e_logbin->SetMarkerStyle(20);
  hTrans_vs_e_logbin->SetMarkerColor(4);
  hTrans_vs_e_logbin->Draw("hist");
  fOutput->cd(); c[ir]->Write(); 
  
  /////////////////////////// Draw cross-section VS energy (converted from TOF) //////////////////////////
  ir++; //c7
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 600, 500);
  c[ir]->cd();
  c[ir]->SetLogy();  
  grENDF->SetTitle("Cross-section (converted from TOF space)");
  grENDF->SetLineWidth(2);
  grENDF->DrawClone("al");
  //grENDF->GetXaxis()->SetRangeUser(40000,70000);
  //grWinters->SetMarkerStyle(25);
  grXsec_vs_energy_from_tof_no_bkg->SetFillColor(kGray);
  grXsec_vs_energy_from_tof_no_bkg->SetLineColor(4);
  grXsec_vs_energy_from_tof_no_bkg->SetMarkerColor(4);
  grXsec_vs_energy_from_tof_no_bkg->Draw("PSame E3");
  grXsec_vs_energy_from_tof_no_bkg->Draw("PSame");  
  //grWinters->Draw("Psame");
  
  l[ir] = new TLegend(0.3,0.7,0.65,0.85);
  l[ir]->AddEntry(grENDF,"ENDF","l");
  //l[ir]->AddEntry(grWinters,"Winters","*l"); 
  l[ir]->AddEntry(grXsec_vs_energy_no_bkg,"ARTIE data","l");
  l[ir]->Draw("same");
  fOutput->cd(); c[ir]->Write();
  
  /////////////////////////// Draw cross-section VS energy after bkg subtraction (linear bin) //////////////////////////
  ir++; //c8
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 600, 500);
  c[ir]->cd();
  //c[ir]->SetLogy();  
  
  grXsec_vs_e_linearbin_no_bkg->GetXaxis()->SetTitle("Kinetic Energy (eV)");
  grXsec_vs_e_linearbin_no_bkg->GetYaxis()->SetTitle("#sigma_{tot} (b)");
  grXsec_vs_e_linearbin_no_bkg->SetLineColor(4);
  grXsec_vs_e_linearbin_no_bkg->SetLineStyle(1);
  grXsec_vs_e_linearbin_no_bkg->SetMarkerStyle(20);
  grXsec_vs_e_linearbin_no_bkg->SetMarkerColor(4);
  grXsec_vs_e_linearbin_no_bkg->SetFillColor(kGray);
  grENDF->SetTitle("Cross-section after bkg subtraction (linear bin)");
  //grENDF->GetXaxis()->SetRangeUser(0, 80000);
  //grENDF->GetYaxis()->SetRangeUser(0, 0.6);
  grENDF->DrawClone("al");
  //grWinters->Draw("Psame");
  grXsec_vs_e_linearbin_no_bkg->Draw("Psame E3");
  grXsec_vs_e_linearbin_no_bkg->Draw("Psame");
  l[ir] = new TLegend(0.3,0.7,0.65,0.85);
  l[ir]->AddEntry(grENDF,"ENDF Alum","l");
  //l[ir]->AddEntry(grWinters,"Winters","l");
  l[ir]->AddEntry(grXsec_vs_e_linearbin_no_bkg,"ARTIE data","l");
  l[ir]->Draw("same");
  fOutput->cd(); c[ir]->Write();  
  
	/////////////////////////// Draw cross-section VS energy before bkg subtraction (log bin) //////////////////////////
	ir++;  //c9
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 600, 500);
  c[ir]->cd();
  c[ir]->SetLogx(); 
  //c[ir]->SetLogy();  
  hXsec_vs_e_logbin->SetLineColor(1);
  hXsec_vs_e_logbin->SetMarkerStyle(20);
  hXsec_vs_e_logbin->SetMarkerColor(1);
  hXsec_vs_e_logbin->SetMarkerSize(1.0);
  hXsec_vs_e_logbin->SetFillColor(kGray);
  grENDF->SetTitle("Before bkg subtraction (log bin)");
  //grENDF->GetXaxis()->SetRangeUser(0, 4e5);
  //grENDF->GetYaxis()->SetRangeUser(0, 0.6);
  grENDF->SetLineWidth(1);
  grENDF->SetLineStyle(2);
  grENDF->SetLineColor(4);
  grENDF->DrawClone("al");
  grENDF_conv->SetLineWidth(1);
  grENDF_conv->SetLineStyle(1);
  grENDF_conv->SetLineColor(4);
  grENDF_conv->Draw("lsame");
  //grWinters->Draw("psame");
  hXsec_vs_e_logbin->Draw("PEsame 3");
  hXsec_vs_e_logbin->Draw("PEsame");
  l[ir] = new TLegend(0.3,0.7,0.65,0.85);
  l[ir]->AddEntry(grENDF,"ENDF (database)","l");
  l[ir]->AddEntry(grENDF_conv,"ENDF (prediction)","l");
  //l[ir]->AddEntry(grWinters,"Winters","l");
  l[ir]->AddEntry(hXsec_vs_e_logbin,"ARTIE","p");
  l[ir]->Draw("same");  
  fOutput->cd(); c[ir]->Write();
  
  /////////////////////////// Draw cross-section VS energy after bkg subtraction (log bin) //////////////////////////
	ir++;  //c10
  c[ir] = new TCanvas(Form("c%d", ir), Form("c%d", ir), 20*ir, 20*ir, 600, 500);
  c[ir]->cd(); 
  c[ir]->SetLogx();  
  //TGaxis::SetMaxDigits(3);
  hXsec_vs_e_logbin_no_bkg->SetLineColor(4);
  hXsec_vs_e_logbin_no_bkg->SetMarkerStyle(20);
  //hXsec_vs_e_logbin_no_bkg->SetMarkerStyle(1);
  hXsec_vs_e_logbin_no_bkg->SetMarkerColor(4);
  hXsec_vs_e_logbin_no_bkg->SetFillColor(kGray);
  TGaxis::SetMaxDigits(3);
  grENDF->SetTitle("");
  grENDF->GetXaxis()->SetTitle("E (eV)");
  grENDF->GetXaxis()->SetNdivisions(505);
  //grENDF->GetXaxis()->SetRangeUser(0, 4e5);
  grENDF->GetYaxis()->SetTitle("#sigma_{tot} (b)");
  //grENDF->GetYaxis()->SetRangeUser(-0.04, 0.6);
  grENDF->SetLineWidth(1);
  grENDF->SetLineStyle(2);
  grENDF->SetLineColor(4);
  grENDF->DrawClone("al");
  grENDF_conv->SetLineWidth(1);
  grENDF_conv->SetLineStyle(1);
  grENDF_conv->SetLineColor(4);
  grENDF_conv->Draw("lsame");
  //grWinters->SetLineWidth(1);
  //grWinters->SetLineStyle(2);
  //grWinters->SetLineColor(2);
  //grWinters->Draw("lsame");
  //hXsec_vs_e_logbin_no_bkg->Draw("Psame E2");
  //hXsec_vs_e_logbin_no_bkg->Draw("Psame");
  grXsec_vs_e_logbin_no_bkg->SetLineColor(1);
  //grXsec_vs_e_logbin_no_bkg->SetLineStyle(1);
  grXsec_vs_e_logbin_no_bkg->SetMarkerStyle(20);
  grXsec_vs_e_logbin_no_bkg->SetMarkerSize(1.0);
  grXsec_vs_e_logbin_no_bkg->SetMarkerColor(1);
  grXsec_vs_e_logbin_no_bkg->SetFillColor(kGray);
  grXsec_vs_e_logbin_no_bkg->Draw("PZsame");
  grXsec_vs_e_logbin_no_bkg->Draw("PZsame");
  l[ir] = new TLegend(0.3,0.65,0.65,0.85);
  l[ir]->AddEntry(grENDF,"ENDF (database)","l");
  l[ir]->AddEntry(grENDF_conv,"ENDF (prediction)","l");
  //l[ir]->AddEntry(grWinters,"Winters","l");
  l[ir]->AddEntry(grXsec_vs_e_logbin_no_bkg,"ARTIE","p");
  l[ir]->Draw("same");  
  fOutput->cd(); c[ir]->Write();
}

std::vector<double> GetTotalErrors(double alumCount, double alumBkg, double alumBkg_high, double alumBkg_low,
	                                 double garCount, double garBkg, double garBkg_high, double garBkg_low,
                                   double alumQbeam, double garQbeam, 
                                   double xsec) {

  double alumError = sqrt(alumCount)/(alumCount-alumBkg);
  double garError = sqrt(garCount)/(garCount-garBkg);
  //double alumbkgError = sqrt(alumBkg)/(alumCount-alumBkg);
  double alumbkgError_low = TMath::Abs(alumBkg-alumBkg_low)/(alumCount-alumBkg);
  double alumbkgError_high = TMath::Abs(alumBkg_high-alumBkg)/(alumCount-alumBkg);
  //double garbkgError = sqrt(garBkg)/(garCount-garBkg);
  double garbkgError_low = TMath::Abs(garBkg-garBkg_low)/(garCount-garBkg);
  double garbkgError_high = TMath::Abs(garBkg_high-garBkg)/(garCount-garBkg);
  double alumQbeamError = sqrt(alumQbeam)/alumQbeam;
  double garQbeamError = sqrt(garQbeam)/garQbeam;
  double statError_transmission_low = sqrt(alumError*alumError + garError*garError + 
                                           alumbkgError_low*alumbkgError_low + garbkgError_low*garbkgError_low + 
                                           alumQbeamError*alumQbeamError + garQbeamError*garQbeamError);
  double statError_transmission_high = sqrt(alumError*alumError + garError*garError + 
                                           alumbkgError_high*alumbkgError_high + garbkgError_high*garbkgError_high + 
                                           alumQbeamError*alumQbeamError + garQbeamError*garQbeamError);
  double statError_xsection_low = 1.0/n_Alum * statError_transmission_low;
  double statError_xsection_high = 1.0/n_Alum * statError_transmission_high;
  double sysError_xsection_low = Parameters::GetSystematicError_Low()*xsec;
  double sysError_xsection_high = Parameters::GetSystematicError_High()*xsec;
  double totalError_xsection_low = sqrt(statError_xsection_low*statError_xsection_low + sysError_xsection_low*sysError_xsection_low);
  double totalError_xsection_high = sqrt(statError_xsection_high*statError_xsection_high + sysError_xsection_high*sysError_xsection_high);
  
  std::vector<double> totalErrors = {totalError_xsection_low, totalError_xsection_high};
  return totalErrors;
}

std::vector<double> GetStatisticalErrors(double alumCount, double alumBkg, double alumBkg_high, double alumBkg_low,
	                                 double garCount, double garBkg, double garBkg_high, double garBkg_low,
                                   double alumQbeam, double garQbeam) {

  double alumError = sqrt(alumCount)/(alumCount-alumBkg);
  double garError = sqrt(garCount)/(garCount-garBkg);
  //double alumbkgError = sqrt(alumBkg)/(alumCount-alumBkg);
  double alumbkgError_low = TMath::Abs(alumBkg-alumBkg_low)/(alumCount-alumBkg);
  double alumbkgError_high = TMath::Abs(alumBkg_high-alumBkg)/(alumCount-alumBkg);
  //double garbkgError = sqrt(garBkg)/(garCount-garBkg);
  double garbkgError_low = TMath::Abs(garBkg-garBkg_low)/(garCount-garBkg);
  double garbkgError_high = TMath::Abs(garBkg_high-garBkg)/(garCount-garBkg);
  double alumQbeamError = sqrt(alumQbeam)/alumQbeam;
  double garQbeamError = sqrt(garQbeam)/garQbeam;
  double statError_transmission_low = sqrt(alumError*alumError + garError*garError + 
                                           alumbkgError_low*alumbkgError_low + garbkgError_low*garbkgError_low + 
                                           alumQbeamError*alumQbeamError + garQbeamError*garQbeamError);
  double statError_transmission_high = sqrt(alumError*alumError + garError*garError + 
                                           alumbkgError_high*alumbkgError_high + garbkgError_high*garbkgError_high + 
                                           alumQbeamError*alumQbeamError + garQbeamError*garQbeamError);
  double statError_xsection_low = 1.0/n_Alum * statError_transmission_low;
  double statError_xsection_high = 1.0/n_Alum * statError_transmission_high;
  
  std::vector<double> statErrors = {statError_xsection_low , statError_xsection_high};
  return statErrors;
}


double chi2() {
  return 0;
}

void GenerateBackground(TH1D* hBkg_density) {
	TCanvas *c_bkg = new TCanvas("", "", 600, 500);
	
	//convert to TGraph
	TGraphErrors *grBkg_density = new TGraphErrors(hBkg_density->GetNbinsX());
	for(int i=0;i<hBkg_density->GetNbinsX();i++) {
	  grBkg_density->SetPoint(i, hBkg_density->GetBinCenter(i+1), hBkg_density->GetBinContent(i+1));	
	  grBkg_density->SetPointError(hBkg_density->GetBinWidth(i+1)*1./2, hBkg_density->GetBinError(i+1));
	}
	
	// bkg model
	double e_bkg[2], log_e_bkg[2];
	double rho_bkg[2], log_rho_bkg[2], rho_bkg_error[2];
	int bin[2];
	// point 1
	e_bkg[0] = 35.e3;
	log_e_bkg[0] = log10(e_bkg[0]);
	rho_bkg[0] = grBkg_density->Eval(e_bkg[0]);
	log_rho_bkg[0] = log10(rho_bkg[0]);
	// point 2
	e_bkg[1] = 88.e3;
	log_e_bkg[1] = log10(e_bkg[1]);
	rho_bkg[1] = grBkg_density->Eval(e_bkg[1]);
	log_rho_bkg[1] = log10(rho_bkg[1]);
	// bkg model
  TGraph* gr_bkg = new TGraph(2, log_e_bkg, log_rho_bkg);
  TF1* f_bkg = new TF1("f_bkg", "[0]*x+[1]", 0, 6);

  //TGraphErrors* gr_bkg = new TGraph(2, e_bkg, rho_bkg);
  //TF1* f_bkg = new TF1("f_bkg", "pow(10, [0]*log10(x) + [1])", 0, 6);
  gr_bkg->Draw("ap*");
//  f_bkg->SetParameter(0, -1.81566);
//  f_bkg->SetParameter(1, -2.21589);
  gr_bkg->Fit(f_bkg, "Q");  
  
  TFile *f_Alum_bkg = new TFile("../Background/ARTIE_Background_Alum.root", "recreate");
  TGraph* grint_E = new TGraph(hBkg_density->GetNbinsX());
  grint_E->SetName("grint_E"); grint_E->SetTitle("grint_E");
  TGraph* grint_E_up = new TGraph(hBkg_density->GetNbinsX());
  grint_E_up->SetName("grint_E_up"); grint_E->SetTitle("grint_E_up");
  TGraph* grint_E_low = new TGraph(hBkg_density->GetNbinsX());
  grint_E_low->SetName("grint_E_low"); grint_E->SetTitle("grint_E_low");
  double energy, binwidth, log_e, log_rho, density;
  double density_up, density_low, count_up, count_low, count;
  for(int i=0;i<hBkg_density->GetNbinsX();i++) {
    energy = 	hBkg_density->GetBinCenter(i+1);
    binwidth = hBkg_density->GetBinWidth(i+1);
    log_e = log10(energy);
    log_rho = f_bkg->Eval(log_e);
    density = pow(10, log_rho);
    grint_E->SetPoint(i, energy, density);
    count = density*binwidth* qbeamtot_gar*1e3;
    count_up = count + sqrt(count);
    count_low = count - sqrt(count);
    density_up = count_up/binwidth/qbeamtot_gar/1e3;
    density_low = count_low/binwidth/qbeamtot_gar/1e3;
    grint_E_up ->SetPoint(i, energy, density_up);
    grint_E_low ->SetPoint(i, energy, density_low);
  }
  
  TCanvas *c_bkg_alum = new TCanvas("", "", 600, 500);
  grint_E->Draw("ap");
  grint_E_up->Draw("same");
  grint_E_low->Draw("same");
  
  f_Alum_bkg->cd();
  grint_E->Write();
  grint_E_up->Write();
  grint_E_low->Write();
  c_bkg_alum->Write();
  f_Alum_bkg->Write();
  f_Alum_bkg->Close();
}

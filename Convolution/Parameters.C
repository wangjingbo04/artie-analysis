/*************************************************************************
    > File Name: Parameters.C
    > Author: Jingbo Wang
    > Mail: jiowang@ucdavis.edu 
    > Created Time: Tue Nov  5 16:57:30 2019
 ************************************************************************/
 
#define Parameters_cxx

#include "Parameters.h"

static Parameters* fgParameters = 0;

Parameters* Parameters::Instance() {
  if( !fgParameters ) {
    fgParameters = new Parameters();
  }
  return fgParameters;
} 

void Parameters::Initialize() {
	fT0Resolution = 125.0; //ns
	fDetectorResolution = 1.79; //ns
  //fFlightPath = 63.87; // m, initial 
  fFlightPath = 64.51; // m
  //fFlightPath = 65.01; // m
  //fTofOffset = -0.070; //us, initial
  fTofOffset = 0.02925; //us
  fNeutronMass = 939.; // MeV
  fSpeedOfLight = 300.; // m/us
  //fColumnDensityAr = 3.4955; // atoms/barn, effective density
  //fColumnDensityAr = 3.29; // atoms/barn, effective density
  fColumnDensityAr = 3.3367690; // atoms/barn, Tyler's effective density
  fColumnDensityCarbon = 0.07; // atoms/barn, effective density
  fColumnDensityAlum =  0.1525;
  fColumnDensityAirNitrogen =  0.006;
  fColumnDensityAirOxygen =  0.0013755;
  fTimeStampOffset = 1.e3; // arbitrary offset between consecutive files
  fTOFCorrFileName = "TOF_Corrections.root";
  Read_Moderation_Time_Correction();
//  fLArRunNos = {20831, 20832, 20833, 20834, 20835, 20836, 20837, 20838, 20839, 20840, // 10/11/2019
//  	            20841, 20842, 20843, 20844, 20845, 20846, 20847, 20848, 20849, 20850, // 10/11/2019
//  	            20852, 20853, 20854,                                                  // 10/11/2019
//  	            20993, 20994, 20995, 20996, 20997,                                   // 10/14/2019
//  	            21004, 21005, 21006};                                                // 10/15/2019
//  fGArRunNos = {21014, 21015, 21016, 21017, 21018, 21019, 21020, 21021, 21022,        // 10/17/2019
//  	            21081, 21082, 21083, 21084, 21085, 21086, 21087, 21088, 21089};       // 10/19/2019	
  	            
  fLArRunNos = {20831, 20832, 20833, 20835, 20836, 20837, 20838, 20839, 20840, // 10/11/2019
  	            20841, 20842, 20844, 20845, 20846, 20848, 20849, 20850, // 10/11/2019
  	            20852, 20853, 20854,                                                  // 10/11/2019
  	            20993, 20994, 20995, 20996, 20997,                                   // 10/14/2019
  	            21004, 21005, 21006};                                                // 10/15/2019
  fGArRunNos = {21014, 21015, 21016, 21017, 21018, 21019, 21020, 21021, 21022,        // 10/17/2019
  	            21081, 21082, 21083, 21084, 21085, 21086, 21087, 21088, 21089};       // 10/19/2019	
  
}

std::vector<int> Parameters::GetLArRuns() {
  return Instance()->fLArRunNos;
}

std::vector<int> Parameters::GetGArRuns() {
  return Instance()->fGArRunNos;
}

Double_t Parameters::GetT0Resolution() {
  return Instance()->fT0Resolution;
}

Double_t Parameters::GetDetectorResolution() {
  return Instance()->fDetectorResolution;
}

Double_t Parameters::GetFlightPath() {
  return Instance()->fFlightPath;
}

Double_t Parameters::GetTofOffset() {
  return Instance()->fTofOffset;
}

Double_t Parameters::GetTimeStampOffset() {
  return Instance()->fTimeStampOffset;
}

Double_t Parameters::GetColumnDensity(TString target) {
	Double_t density = -1.;
  if(target == "Argon") density = Instance()->fColumnDensityAr;	
  else if(target == "Carbon") density = Instance()->fColumnDensityCarbon;	
  else if(target == "Aluminium") density = Instance()->fColumnDensityAlum;
  else if(target == "AirNitrogen") density  = Instance()->fColumnDensityAirNitrogen;
  else if(target == "AirOxygen") density  = Instance()->fColumnDensityAirOxygen;
  else cout<<"Target material wasn't used in ARTIE. Available materials: Argon, Carbon, Aluminium"<<endl;
  return density;
}

TGraph* Parameters::GetTOFCorrectionGraph() {
  return Instance()->fTOFCorr;	
}

TGraph* Parameters::ENDFArgon() {
   // ENDF natural argon
  TFile *fENDF = new TFile("../../ENDF/xsec_tot_argon_nat.root");	
	grENDFArgon = (TGraph*)fENDF->Get("Ar-nat");
	grENDFArgon->SetNameTitle("ENDF Ar-nat", "ENDF Ar-nat");  
  grENDFArgon->SetLineColor(1);
  grENDFArgon->SetLineWidth(2);  
  TGraph *grENDF_rescale = new TGraph();  
  int nPoints = grENDFArgon->GetN(); // number of points 
  for(int i=0; i < nPoints; ++i) {
     double x,y;
     grENDFArgon->GetPoint(i, x, y); //eV
     grENDF_rescale->SetPoint(i, x, y); 
  }                        
  grENDF_rescale->GetXaxis()->SetTitle("Energy [eV]");
  grENDF_rescale->GetYaxis()->SetTitle("Cross-section [barn]");
  fENDF->Close();
  delete fENDF; fENDF = 0;	
  return grENDFArgon;
}

TGraph* Parameters::GetENDFArgon() {
  return Instance()->ENDFArgon();
}

TGraph* Parameters::ENDFAl6061() {
	grENDFAl6061 = new TGraph();
   // ENDF natural argon
  TFile *fENDF = new TFile("../../ENDF/sim_al6061.root");	
  TH1D *hENDF_al6061 = (TH1D*)fENDF->Get("hAl6061_ENDF");
	for(int i=0; i<hENDF_al6061->GetNbinsX(); i++) {
	  double e = hENDF_al6061->GetBinCenter(i+1);
	  double xsec = hENDF_al6061->GetBinContent(i+1);
	  if(e*1e6>0.1) {  	
	    grENDFAl6061->SetPoint(i, e*1e6, xsec);
	  }
	}
  fENDF->Close();
  delete fENDF; fENDF = 0;	
  return grENDFAl6061;
}

TGraph* Parameters::GetENDFAl6061() {
  return Instance()->ENDFAl6061();
}

TGraphErrors* Parameters::WintersXsec() {
  
  // Winters' natural Argon
  double x = 0, y = 0, dx = 0, dy=0;
	int counter = 0;
  grWinters = new TGraphErrors();
  std::ifstream fWinters("../../ENDF/Winters.txt", ios::in);
  while(!fWinters.eof() ) {
    fWinters>>x>>y>>dy;
    grWinters->SetPoint(counter, x*1e6, y);
    grWinters->SetPointError(counter, dx, dy);
    counter++;   
  }
  grWinters->SetNameTitle("Winters' data", "Winters' data");  
  grWinters->SetLineColor(2);
  grWinters->SetMarkerColor(2);
  grWinters->SetLineWidth(2);  
  return grWinters;
}

TGraph* Parameters::ENDFCarbon() {
  
  double x = 0, y = 0, dx = 0, dy=0;
	int counter = 0;
  grENDFCarbon = new TGraphErrors();
  std::ifstream fENDFCarbon("../../ENDF/xsec_tot_nat-C.dat", ios::in);
  while(!fENDFCarbon.eof() ) {
    fENDFCarbon>>x>>y;
    grENDFCarbon->SetPoint(counter, x*1e6, y);
    counter++;   
  }
  grENDFCarbon->SetNameTitle("ENDFCarbon' data", "ENDFCarbon' data");  
  grENDFCarbon->SetLineColor(2);
  grENDFCarbon->SetMarkerColor(2);
  grENDFCarbon->SetLineWidth(2);  
  return grENDFCarbon;
}


TGraph* Parameters::GetENDFCarbon() {
  return Instance()->ENDFCarbon();
}


TGraphErrors* Parameters::GetWintersXsec() {
  return Instance()->WintersXsec();
}



Double_t Parameters::GetEnergyFromTOF(Double_t l, Double_t tof, Double_t dt) { // us -> keV                                                                    
  Double_t MN = 939.*1000.0;  // keV                                                                       
  Double_t C  = 300.;         // m / us                                                                                                                                                                                                          
  Double_t beta = (l / (tof+dt)) / C;                                                                        
  Double_t gamma = sqrt(1.0 / (1 - beta*beta));                                                            
  return (gamma - 1.0)*MN;                                                                               
}

Double_t Parameters::GetTOFFromEnergy(Double_t l, Double_t e, Double_t dt) { // keV -> us
  Double_t MN = 939.*1000.0;  // keV 
  Double_t C  = 3.e2;         // m / us
  Double_t gamma = sqrt(1-1/(1+e/MN)/(1+e/MN));
  return l/C/gamma - dt; // us
}

Double_t Parameters::CalibrateTOF(Double_t tof_raw) {
  return Instance()->GetTOFCorrectionGraph()->Eval(tof_raw);
}

Bool_t Parameters::Read_Moderation_Time_Correction() {
	TFile f(fTOFCorrFileName);
	if(f.IsZombie()) {
  	cout<<"Error: TOF correction file "<<fTOFCorrFileName<<" not found!"<<endl;
    return false;
  }
	fTOFCorr = (TGraph*)f.Get("TOF_Corrections");
	return true;
}

void Parameters::PrintParameters() { 
  cout << "FlightPath = "<< Instance()->fFlightPath<<" m"<<endl;
  cout << "TOFOffset = "<< Instance()->fTofOffset<<" us"<<endl;
  cout << "Effective Ar column density = "<< Instance()->fColumnDensityAr<<" atoms/barn"<<endl;
}              



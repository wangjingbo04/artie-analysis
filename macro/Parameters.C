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
	fArTargetLength = 168.; // cm
  fFlightPath = 63.87; // m
  fTofOffset = 0.4206; //us
  fNeutronMass = 939.565; // MeV
  fSpeedOfLight = 299.792458; // m/us
  //fColumnDensityAr = 3.4955; // atoms/barn, effective density
  //fColumnDensityAr = 3.29; // atoms/barn, effective density
  fColumnDensityAr = 3.3367690; // atoms/barn, Tyler's effective densit
  //fColumnDensityAr = 3.308; // atoms/barn, Bob's effective density
  fColumnDensityCarbon = 0.07; // atoms/barn, effective density
  fColumnDensityAlum =  0.1525;
  fColumnDensityAirNitrogen =  0.006;
  fColumnDensityAirOxygen =  0.0013755;
  fAtmPressure = 801.4; // Avg: 801.4 mbar; Min: 789.8 mbar; Max: 811 mbar (numbers from Yash)
  fAtmTemperature = 281.55; //unit in K. average=8.4C, Max = 23.8C, Min = -12 C (Numbers from Yash)
  fGArDensityStp = 0.00178; // in uint g/cm^3
  fLArTargetDensity = 1.318; // g/cm^3  
  fGArTargetDensity = fGArDensityStp*(fAtmPressure/1013.25)*(273.15/fAtmTemperature);
  fTimeStampOffset = 1.e3; // arbitrary offset between consecutive files
  
  // parameter uncertainty
  fEffectiveDensityFracErrors = {0.013, 0.013}; // double-sided fractional error on effective density
  fLArCount_FillPeriodCut_FracErrors = {0.0014, 0.}; // one-sided positive fractional error on LAr count due to overall stability
  fLArCount_IceBuildup_FracErrors = {0.019, 0.}; //one-sided positive fractional error on LAr count due to ice buildup (average effect)
  
  // TOF calibration file
  fTOFCorrFileName = "../TOF_Corrections/TOF_Corrections.root";
  Read_Moderation_Time_Correction();
//  fLArRunNos = {20831, 20832, 20834, 20835, 20836, 20837, 20838, 20839, 20840, // 10/11/2019
//  	            20841, 20842, 20844, 20845, 20846, 20848, 20849, 20850, // 10/11/2019
//  	            20852, 20853, 20854,                                                  // 10/11/2019
//  	            20993, 20994, 20995, 20996, 20997,                                   // 10/14/2019
//  	            21004, 21005, 21006};                                                // 10/15/2019
  fLArRunNos = {20833, 20836, 20838, // 10/11/2019
  	            20841, 20842, 20845, 20846, 20849, 
  	           // 20850, 20852, 20853, 20854,                                         // 10/11/2019
  	            20993, 20994, 20995, 20996, 20997,                                   // 10/14/2019
  	            21004, 21005, 21006};                                                // 10/15/2019
  fGArRunNos = {21014, 21015, 21016, 21017, 21018, 21019, 21020, 21021, 21022,        // 10/17/2019
  	            21081, 21082, 21083, 21084, 21085, 21086, 21087, 21088, 21089};       // 10/19/2019	
  fAlumRunNos = {21030, 21031, 21032, 21033, 21034, 21035, 21036, 21037, 21038, 21039, 
                 21040, 21041, 21042, 21043, 21044, 21045, 21046, 21047, 21048, 21049, 21050};                                                
  fAlumGArRunNos = {21014, 21015, 21016, 21017, 21018, 21019, 21020, 21021, 21022};
  
  fCarbonRunNos = {21068, 21069, 21070, 21071, 21072, 21073, 21074, 21075, 21076, 21077, 21078, 21079};                                                
  fCarbonGArRunNos = {21014, 21015, 21016, 21017, 21018, 21019, 21020, 21021, 21022};      
  
/*  fSystematicError_plus = sqrt(0.011*0.011 + //overall beam instability
                               0.013*0.013 +  // effective target density
                               0.004*0.004);  // atmospheric pressure
                               
  fSystematicError_minus = sqrt(0.011*0.011 +  //overall beam instability
                              0.031*0.031 +  // filling period instability
                              0.013*0.013 + // effective target density
                              0.024*0.024 +  // ice buildup
                              0.004*0.004);  // atmospheric pressure*/
                              
  fSystematicError_plus = 0.013;  // effective target density
                               
  fSystematicError_minus = sqrt(0.00014*0.00014 +  // filling period cut
                              0.013*0.013 + // effective target density
                              0.012*0.012); // ice buildup
                              
}

std::vector<int> Parameters::GetLArRuns() {
  return Instance()->fLArRunNos;
}

std::vector<int> Parameters::GetGArRuns() {
  return Instance()->fGArRunNos;
}

std::vector<int> Parameters::GetAlumRuns() {
  return Instance()->fAlumRunNos;
}

std::vector<int> Parameters::GetAlumGArRuns() {
  return Instance()->fAlumGArRunNos;
}

std::vector<int> Parameters::GetCarbonRuns() {
  return Instance()->fCarbonRunNos;
}

std::vector<int> Parameters::GetCarbonGArRuns() {
  return Instance()->fCarbonGArRunNos;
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
  if(target == "Argon") {
  	//density = Instance()->fColumnDensityAr;	
  	density = Instance()->fArTargetLength*(Instance()->fLArTargetDensity-Instance()->fGArTargetDensity)
  	          *6.02e23/39.948*1e-24;
  }
  else if(target == "Carbon") density = Instance()->fColumnDensityCarbon;	
  else if(target == "Aluminium") density = Instance()->fColumnDensityAlum;
  else if(target == "AirNitrogen") density  = Instance()->fColumnDensityAirNitrogen;
  else if(target == "AirOxygen") density  = Instance()->fColumnDensityAirOxygen;
  else cout<<"Target material wasn't used in ARTIE. Available materials: Argon, Carbon, Aluminium"<<endl;
  cout<<"Target Column density = "<<density<<" atoms/barn"<<endl;
  return density;
}

TGraph* Parameters::GetTOFCorrectionGraph() {
  return Instance()->fTOFCorr;	
}

Double_t Parameters::GetSystematicError_plus() {
  return Instance()->fSystematicError_plus;	
}

Double_t Parameters::GetSystematicError_minus() {
  return Instance()->fSystematicError_minus;	
}

TGraph* Parameters::ENDFArgon() {
   // ENDF natural argon
  TFile *fENDF = new TFile("../ENDF/xsec_tot_argon_nat.root");	
	grENDF = (TGraph*)fENDF->Get("Ar-nat");
	grENDF->SetNameTitle("ENDF Ar-nat", "ENDF Ar-nat");  
  grENDF->SetLineColor(1);
  grENDF->SetLineWidth(2);  
  TGraph *grENDF_rescale = new TGraph();  
  int nPoints = grENDF->GetN(); // number of points 
  for(int i=0; i < nPoints; ++i) {
     double x,y;
     grENDF->GetPoint(i, x, y); //eV
     grENDF_rescale->SetPoint(i, x, y); 
  }                        
  grENDF_rescale->GetXaxis()->SetTitle("Energy [eV]");
  grENDF_rescale->GetYaxis()->SetTitle("Cross-section [barn]");
  fENDF->Close();
  delete fENDF; fENDF = 0;	
  return grENDF;
}

TGraph* Parameters::GetENDFArgon() {
  return Instance()->ENDFArgon();
}

TGraph* Parameters::ENDFAl6061() {
	grENDFAl6061 = new TGraph();
   // ENDF natural argon
  TFile *fENDF = new TFile("../ENDF/sim_al6061.root");	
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


TGraph* Parameters::ENDFArgon_Convoluted() {
   // ENDF natural argon
  TFile *fENDF = new TFile("../Convolution/argon_convolution_v1.root");	
  TH1D *hXsec_conv = (TH1D*)fENDF->Get("xsec_vs_e_logbin_conv");
  
  std::vector<double> energy, xsection; 
  for(int i=0; i<hXsec_conv->GetNbinsX(); i++) {
    double e = hXsec_conv->GetBinCenter(i+1);
    double xsec = hXsec_conv->GetBinContent(i+1);
    if(xsec<9999) {
    	energy.push_back(e);
    	xsection.push_back(xsec);
    }
  }                    
  grENDF_conv = new TGraph(energy.size());
	grENDF_conv->SetName("ENDF_Ar-nat_convoluted");
	grENDF_conv->SetTitle("ENDF Ar-nat convoluted");  
  for(int i=0;i<energy.size();i++) {
    grENDF_conv->SetPoint(i, energy.at(i), xsection.at(i));	
  }
  fENDF->Close();
  delete fENDF; fENDF = 0;	
  return grENDF_conv;
}

TGraph* Parameters::GetENDFAl6061_Convoluted() {
  return Instance()->ENDFAl6061_Convoluted();
}

TGraph* Parameters::ENDFAl6061_Convoluted() {
   // ENDF natural argon
  TFile *fENDF = new TFile("../Convolution/alum_convolution_v1.root");	
  TH1D *hXsec_conv = (TH1D*)fENDF->Get("xsec_vs_e_logbin_conv");
  
  std::vector<double> energy, xsection; 
  for(int i=0; i<hXsec_conv->GetNbinsX(); i++) {
    double e = hXsec_conv->GetBinCenter(i+1);
    double xsec = hXsec_conv->GetBinContent(i+1);
    if(xsec<9999) {
    	energy.push_back(e);
    	xsection.push_back(xsec);
    }
  }                    
  grENDF_conv = new TGraph(energy.size());
	grENDF_conv->SetName("ENDF_Al-6061_convoluted");
	grENDF_conv->SetTitle("ENDF Al-6061 convoluted");  
  for(int i=0;i<energy.size();i++) {
    grENDF_conv->SetPoint(i, energy.at(i), xsection.at(i));	
  }
  fENDF->Close();
  delete fENDF; fENDF = 0;	
  return grENDF_conv;
}

TGraph* Parameters::GetENDFArgon_Convoluted() {
  return Instance()->ENDFArgon_Convoluted();
}

TGraph* Parameters::ENDFCarbon() {
  
  double x = 0, y = 0, dx = 0, dy=0;
	int counter = 0;
  grENDFCarbon = new TGraphErrors();
  std::ifstream fENDFCarbon("../ENDF/xsec_tot_nat-C.dat", ios::in);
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

TGraph* Parameters::ENDFCarbon_Convoluted() {
   // ENDF natural argon
  TFile *fENDF = new TFile("../Convolution/carbon_convolution.root");	
  TH1D *hXsec_conv = (TH1D*)fENDF->Get("xsec_vs_e_logbin_conv");
  
  std::vector<double> energy, xsection; 
  for(int i=0; i<hXsec_conv->GetNbinsX(); i++) {
    double e = hXsec_conv->GetBinCenter(i+1);
    double xsec = hXsec_conv->GetBinContent(i+1);
    if(xsec<9999) {
    	energy.push_back(e);
    	xsection.push_back(xsec);
    }
  }                    
  grENDF_conv = new TGraph(energy.size());
	grENDF_conv->SetName("ENDF_Carbon-nat_convoluted");
	grENDF_conv->SetTitle("ENDF Carbon-nat convoluted");  
  for(int i=0;i<energy.size();i++) {
    grENDF_conv->SetPoint(i, energy.at(i), xsection.at(i));	
  }
  fENDF->Close();
  delete fENDF; fENDF = 0;	
  return grENDF_conv;
}

TGraph* Parameters::GetENDFCarbon_Convoluted() {
  return Instance()->ENDFCarbon_Convoluted();
}

TGraphErrors* Parameters::WintersXsec() {
  
  // Winters' natural Argon
  double x = 0, y = 0, dx = 0, dy=0;
	int counter = 0;
  grWinters = new TGraphErrors();
  std::ifstream fWinters("../ENDF/Winters.txt", ios::in);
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


TGraphErrors* Parameters::GetWintersXsec() {
  return Instance()->WintersXsec();
}

TH1D* Parameters::LAr_120minRate() {
  TFile *fLAr_120minRate = new TFile("../Background/LAr_120minRate.root");	
  TH1D *hLAr_120minRate = new TH1D();
  hLAr_120minRate = (TH1D*)fLAr_120minRate->Get("hist");
  return hLAr_120minRate;
}

TH1D* Parameters::GetLAr_120minRate() {
  return 	Instance()->LAr_120minRate();
}

TH1D* Parameters::Air_120minRate() {
  TFile *fAir_120minRate = new TFile("../Background/Air_120minRate.root");	
  TH1D *hAir_120minRate = new TH1D();
  hAir_120minRate = (TH1D*)fAir_120minRate->Get("hist");
  return hAir_120minRate;
}

TH1D* Parameters::GetAir_120minRate() {
  return 	Instance()->Air_120minRate();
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

std::vector<double> Parameters::GetEffectiveDensityFracErrors() {
  return Instance()->fEffectiveDensityFracErrors;	
}
std::vector<double> Parameters::GetLArCount_FillPeriodCut_FracErrors() {
  return Instance()->fLArCount_FillPeriodCut_FracErrors;	
}
std::vector<double> Parameters::GetLArCount_IceBuildup_FracErrors() {
  return Instance()->fLArCount_IceBuildup_FracErrors;	
}

void Parameters::PrintParameters() { 
  cout << "FlightPath = "<< Instance()->fFlightPath<<" m"<<endl;
  cout << "TOFOffset = "<< Instance()->fTofOffset<<" us"<<endl;
  cout << "Effective Ar column density = "<< Instance()->fColumnDensityAr<<" atoms/barn"<<endl;
}              



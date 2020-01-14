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
  fFlightPath = 63.36; // m
  fTofOffset = 0.3198; //us
  fNeutronMass = 939.; // MeV
  fSpeedOfLight = 300.; // m/us
  fColumnDensityAr = 3.4955; // atoms/barn, effective density
  fColumnDensityCarbon = 0.035; // atoms/barn, effective density  
  fColumnDensityAlum =  0.1525;  
  fColumnDensityAirNitrogen =  0.006;
  fColumnDensityAirOxygen =  0.0013755;
  fTimeStampOffset = 1.e3; // arbitrary offset between consecutive files
  fTOFCorrFileName = "../TOF_Corrections/TOF_Corrections.root";
  Read_Moderation_Time_Correction();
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

Double_t Parameters::GetEnergyFromTOF(Double_t l, Double_t tof, Double_t dt) {                                                                     
  Double_t MN = 939.*1000.0;  // keV                                                                       
  Double_t C  = 300.;         // m / us                                                                                                                                                                                                          
  Double_t beta = (l / (tof+dt)) / C;                                                                        
  Double_t gamma = sqrt(1.0 / (1 - beta*beta));                                                            
  return (gamma - 1.0)*MN;                                                                               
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



/*************************************************************************
    > File Name: Parameters.h
    > Author: Jingbo Wang
    > Mail: jiowang@ucdavis.edu 
    > Created Time: Tue Nov  5 16:57:30 2019
 ************************************************************************/

#ifndef Parameters_h
#define Parameters_h

class Parameters {
public :  
  Parameters();
  virtual ~Parameters();
  static Parameters* Instance();
  static Double_t GetFlightPath();
  static Double_t GetTofOffset();
  static Double_t GetTimeStampOffset();
  static Double_t GetColumnDensity(TString target);
  static Double_t GetEnergyFromTOF(Double_t l, Double_t tof, Double_t dt); 
  static Double_t CalibrateTOF(Double_t tof_raw);
  static TGraph* GetTOFCorrectionGraph();
  static void PrintParameters();  

private:
	void Initialize();
	Bool_t Read_Moderation_Time_Correction();
  Double_t fFlightPath; // m 
  Double_t fTofOffset; //us
  Double_t fNeutronMass; // MeV
  Double_t fSpeedOfLight; // m/us
  Double_t fColumnDensityAr; // atoms/barn, effective density  
  Double_t fColumnDensityCarbon;
  Double_t fColumnDensityAlum;
  Double_t fColumnDensityAirNitrogen; // atoms/barn, effective density  
  Double_t fColumnDensityAirOxygen; // atoms/barn, effective density  
  Double_t fTimeStampOffset; // arbitrary offset between consecutive files
  TString fTOFCorrFileName;
  TGraph* fTOFCorr;
  
};

#endif

#ifdef Parameters_cxx

Parameters::Parameters() {
	Initialize();
}

Parameters::~Parameters() {
	
}

#endif // #ifdef Parameters_cxx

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
  static Double_t GetT0Resolution();
  static Double_t GetDetectorResolution();
  static Double_t GetFlightPath();
  static Double_t GetTofOffset();
  static Double_t GetTimeStampOffset();
  static Double_t GetColumnDensity(TString target);
  static Double_t GetEnergyFromTOF(Double_t l, Double_t tof, Double_t dt);  // keV
  static Double_t GetTOFFromEnergy(Double_t l, Double_t e, Double_t dt);  // us
  static Double_t CalibrateTOF(Double_t tof_raw);
  static TGraph* GetTOFCorrectionGraph();
  static TGraphErrors* GetWintersXsec();
  static TGraph* GetENDFArgon();
  static TGraph* GetENDFAl6061();
  static TGraph* GetENDFCarbon(); 
  static std::vector<int> GetLArRuns();
  static std::vector<int> GetGArRuns();
  static void PrintParameters();  

private:
	void Initialize();
	TGraphErrors* WintersXsec();
  TGraph* ENDFArgon();
  TGraph* ENDFAl6061();
  TGraph* ENDFCarbon();
	Bool_t Read_Moderation_Time_Correction();
	Double_t fT0Resolution;
	Double_t fDetectorResolution;
  Double_t fFlightPath; // m 
  Double_t fTofOffset; // us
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
  TGraphErrors *grWinters; // Winters' cross section measurement in 1990s
  TGraph* grENDFArgon; // Argon ENDF cross section
  TGraph* grENDFAl6061; // Al6061 ENDF cross section
  TGraph* grENDFCarbon; // Al6061 ENDF cross section
  std::vector<int> fLArRunNos; // liquid argon runs used for analysis
  std::vector<int> fGArRunNos; // gaseous argon runs used for analysis
  
};

#endif

#ifdef Parameters_cxx

Parameters::Parameters() {
	Initialize();
}

Parameters::~Parameters() {
	
}

#endif // #ifdef Parameters_cxx

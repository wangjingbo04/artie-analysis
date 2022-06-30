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
  static TGraph* GetENDFArgon_Convoluted();
  static TGraph* GetENDFAl6061();           
  static TGraph* GetENDFAl6061_Convoluted();  
  static TGraph* GetENDFCarbon_Convoluted();  
  static TGraph* GetENDFCarbon(); 
  static TH1D* GetLAr_120minRate();
  static TH1D* GetAir_120minRate();
  static std::vector<int> GetLArRuns();
  static std::vector<int> GetGArRuns();
  static std::vector<int> GetAlumRuns();
  static std::vector<int> GetAlumGArRuns();
  static std::vector<int> GetCarbonRuns();
  static std::vector<int> GetCarbonGArRuns();
  static Double_t GetSystematicError_plus();
  static Double_t GetSystematicError_minus();
  static void PrintParameters();  

private:
	void Initialize();
	TGraphErrors* WintersXsec();
  TGraph* ENDFArgon();
  TGraph* ENDFArgon_Convoluted();
  TGraph* ENDFAl6061();
  TGraph* ENDFAl6061_Convoluted();
  TGraph* ENDFCarbon();
  TGraph* ENDFCarbon_Convoluted();
  TH1D* LAr_120minRate();
  TH1D* Air_120minRate();
	Bool_t Read_Moderation_Time_Correction();
	Double_t fArTargetLength;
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
  Double_t fLArTargetDensity; // measured at UC Davis
  Double_t fGArDensityStp; // in uint g/cm^3
  Double_t fGArTargetDensity; // in uint g/cm^3
  Double_t fAtmPressure; // in unit mbar
  Double_t fAtmTemperature; // in unit K
  Double_t fTimeStampOffset; // arbitrary offset between consecutive files
  TString fTOFCorrFileName;
  TGraph* fTOFCorr;
  TGraphErrors *grWinters; // Winters' cross section measurement in 1990s
  TGraph* grENDF; // ENDF cross section
  TGraph* grENDF_conv; // convoluted with moderator response resolution
  TGraph* grENDFAl6061; // Al6061 ENDF cross section
  TGraph* grENDFAl6061_conv; // convoluted Al6061 ENDF cross section
  TGraph* grENDFCarbon; // natrual carbon ENDF cross section
  TGraph* grENDFCarbon_conv; // natrual carbon ENDF cross section
  TH1D* fLAr_120minRate; // beam rate through liquid argon target binned with 2 hours. 
  TH1D* fAir_120minRate; // beam rate through air target binned with 2 hours. 
  std::vector<int> fLArRunNos; // liquid argon runs used for analysis
  std::vector<int> fGArRunNos; // gaseous argon runs used for analysis
  std::vector<int> fAlumRunNos; // aluminium runs
  std::vector<int> fAlumGArRunNos; // gaseous runs used for aluminium analysis
  std::vector<int> fCarbonRunNos; 
  std::vector<int> fCarbonGArRunNos; 
  Double_t fSystematicError_plus;
  Double_t fSystematicError_minus;
};

#endif

#ifdef Parameters_cxx

Parameters::Parameters() {
	Initialize();
}

Parameters::~Parameters() {
	
}

#endif // #ifdef Parameters_cxx

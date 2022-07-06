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
  static double GetT0Resolution();
  static double GetDetectorResolution();
  static double GetFlightPath();
  static double GetTofOffset();
  static double GetTimeStampOffset();
  static double GetColumnDensity(TString target);
  static double GetEnergyFromTOF(double l, double tof, double dt);  // keV
  static double GetTOFFromEnergy(double l, double e, double dt);  // us
  static double CalibrateTOF(double tof_raw);
  static double GetLArLongtermFracError();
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
  static double GetSystematicError_plus();
  static double GetSystematicError_minus();
  static std::vector<double> GetEffectiveDensityFracErrors();
  static std::vector<double> GetLArCount_FillPeriodCut_FracErrors();
  static std::vector<double> GetLArCount_IceBuildup_FracErrors();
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
	double fArTargetLength;
	double fT0Resolution;
	double fDetectorResolution;
  double fFlightPath; // m 
  double fTofOffset; // us
  double fNeutronMass; // MeV
  double fSpeedOfLight; // m/us
  double fColumnDensityAr; // atoms/barn, effective density  
  double fColumnDensityCarbon;
  double fColumnDensityAlum;
  double fColumnDensityAirNitrogen; // atoms/barn, effective density  
  double fColumnDensityAirOxygen; // atoms/barn, effective density  
  double fLArTargetDensity; // measured at UC Davis
  double fGArDensityStp; // in uint g/cm^3
  double fGArTargetDensity; // in uint g/cm^3
  double fAtmPressure; // in unit mbar
  double fAtmTemperature; // in unit K
  double fTimeStampOffset; // arbitrary offset between consecutive files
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
  double fSystematicError_plus;
  double fSystematicError_minus;
  
  std::vector<double> fEffectiveDensityFracErrors;
  std::vector<double> fLArCount_FillPeriodCut_FracErrors;
  std::vector<double> fLArCount_IceBuildup_FracErrors;
};

#endif

#ifdef Parameters_cxx

Parameters::Parameters() {
	Initialize();
}

Parameters::~Parameters() {
	
}

#endif // #ifdef Parameters_cxx

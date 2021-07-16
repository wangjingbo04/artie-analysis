/*************************************************************************
    > File Name: ArgonXsec.h
    > Author: Jingbo Wang
    > Mail: jiowang@ucdavis.edu 
    > Created Time: Tue Nov  5 16:57:30 2019
 ************************************************************************/

#ifndef ArgonXsec_h
#define ArgonXsec_h

class ArgonXsec {
public :  
  ArgonXsec(ArtieData* data, TString runtype);
  virtual ~ArgonXsec();
  virtual int Cut(Long64_t entry);
  virtual void Initialize();
  virtual void Execute();
  virtual void Finalize(); 
  
private:         
  ArtieData *fData;
  TString fRuntype;
  
  //histograms
  TH1D* fhTofLinearBin;
  TH1D* fhEneLinearBin;
  TH1D* fhEneLogBin;
  
  TH1D* fhScaler;
  TH1D* fht0s;
  TH1D* fhQbeam; 
  TH1D* fhClic;
  
  TH1D* fhScaler_raw;
  TH1D* fht0s_raw;
  TH1D* fhQbeam_raw; 
  TH1D* fhClic_raw;  
  
  TH2D* fhRetrigger;
  TH2D* fhIfast_vs_Islow;
  
  TH1I *hQbeamTot;

};

#endif

#ifdef ArgonXsec_cxx

ArgonXsec::ArgonXsec(ArtieData* data, TString runtype) {
  //fObjManager = obj;
  fData = data;
  fRuntype = runtype;
  Initialize();
}

ArgonXsec::~ArgonXsec() {
	
}

int ArgonXsec::Cut(Long64_t entry)
{
// This function may be called from Execute().
// returns  1 if entry is accepted.
// returns -1 otherwise.
   return 1;
}


#endif // #ifdef ArgonXsec_cxx

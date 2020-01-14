//////////////////////////////////////////////////////////
// This class has been automatically generated on
// Fri Nov  8 01:58:42 2019 by ROOT version 6.08/00
// from TTree artie/
// found on file: S1Run_20852_100ns_CW_0ns_CBT_0ns_DEBT.root
//////////////////////////////////////////////////////////

#ifndef ArtieData_h
#define ArtieData_h

// Header file for the classes stored in the TTree if any.

class ArtieData {
public :
   TChain          *fChain;   //!pointer to the analyzed TTree or TChain
   int           fCurrent; //!current Tree number in a TChain
   int           fScaler = 0;
   int					 fVerbosity = 1;

// Fixed size dimensions of array or collections stored in the TTree if any.

   // Declaration of leaf types
   int           evtno;
   int           det_flag;
   double        islow2;
   double        ifast2;
   double        tof2;
   double				 timestamp2;
   double        islow3;
   double        ifast3;
   double        tof3;
   double				 timestamp3;
   double        scaler_timestamp;
   double        t0s;
   double        Qbeam;
   double        clic;

   // List of branches
   TBranch        *b_evtno;   //!
   TBranch        *b_det_flag;   //!
   TBranch        *b_islow2;   //!
   TBranch        *b_ifast2;   //!
   TBranch        *b_tof2;   //!
   TBranch				*b_timestamp2;
   TBranch        *b_islow3;   //!
   TBranch        *b_ifast3;   //!
   TBranch        *b_tof3;   //!
   TBranch				*b_timestamp3;
   TBranch        *b_scaler_timestamp;   //!
   TBranch        *b_t0s;   //!
   TBranch        *b_Qbeam;   //!
   TBranch        *b_clic;   //!
   
   // Analysis parameters
   double 			last_timestamp[2] = {0,0};
   double				last_islow[2] = {0,0};
   double				last_ifast[2] = {0,0};
   double 			last_valid_timestamp[2] = {0,0};
   double				last_valid_islow[2] = {0,0};
   double				last_valid_ifast[2] = {0,0};
   int					events_processed = 0;
   int					events_invalid = 0;
   int					total_qbeam = 0;
   vector<int>	file_RunNumbers;

   ArtieData();
   virtual ~ArtieData();
   virtual int    Cut(Long64_t entry);
   virtual int    GetEntry(Long64_t entry);
   virtual Long64_t LoadTree(Long64_t entry);
   virtual void     Init();
   virtual Bool_t   Notify();
   virtual void     Show(Long64_t entry = -1);
   virtual Bool_t   AddFile(TString file, Int_t runNo);
};

#endif

#ifdef ArtieData_cxx
ArtieData::ArtieData() : fChain(0) 
{
	fChain = new TChain("artie","fChain");
  Init();
}

ArtieData::~ArtieData()
{
   if (!fChain) return;
   delete fChain->GetCurrentFile();
}

int ArtieData::GetEntry(Long64_t entry)
{
// Read contents of entry.
   if (!fChain) return 0;
   int status = fChain->GetEntry(entry);
   return status;
}
Long64_t ArtieData::LoadTree(Long64_t entry)
{
// Set the environment to read one entry
   if (!fChain) return -5;
   Long64_t centry = fChain->LoadTree(entry);
   if (centry < 0) return centry;
   if (fChain->GetTreeNumber() != fCurrent) {
      fCurrent = fChain->GetTreeNumber();
      Notify();
   }
   return centry;
}

void ArtieData::Init()
{
   // The Init() function is called when the selector needs to initialize
   // a new tree or chain. Typically here the branch addresses and branch
   // pointers of the tree will be set.
   // It is normally not necessary to make changes to the generated
   // code, but the routine can be extended by the user if needed.
   // Init() will be called many times when running on PROOF
   // (once per file to be processed).

   // Set branch addresses and branch pointers
   fCurrent = -1;
   fChain->SetMakeClass(1);

   fChain->SetBranchAddress("evtno", &evtno, &b_evtno);
   fChain->SetBranchAddress("det_flag", &det_flag, &b_det_flag);
   fChain->SetBranchAddress("islow2", &islow2, &b_islow2);
   fChain->SetBranchAddress("ifast2", &ifast2, &b_ifast2);
   fChain->SetBranchAddress("tof2", &tof2, &b_tof2);
   fChain->SetBranchAddress("timestamp2", &timestamp2, &b_timestamp2);
   fChain->SetBranchAddress("islow3", &islow3, &b_islow3);
   fChain->SetBranchAddress("ifast3", &ifast3, &b_ifast3);
   fChain->SetBranchAddress("tof3", &tof3, &b_tof3);
   fChain->SetBranchAddress("timestamp3", &timestamp3, &b_timestamp3);
   fChain->SetBranchAddress("scaler_timestamp", &scaler_timestamp, &b_scaler_timestamp);
   fChain->SetBranchAddress("t0s", &t0s, &b_t0s);
   fChain->SetBranchAddress("Qbeam", &Qbeam, &b_Qbeam);
   fChain->SetBranchAddress("clic", &clic, &b_clic);
   Notify();
}

Bool_t ArtieData::Notify()
{
   // The Notify() function is called when a new file is opened. This
   // can be either for a new TTree in a TChain or when when a new TTree
   // is started when using PROOF. It is normally not necessary to make changes
   // to the generated code, but the routine can be extended by the
   // user if needed. The return value is currently not used.

   return kTRUE;
}

void ArtieData::Show(Long64_t entry)
{
// Print contents of entry.
// If entry is not specified, print current entry
   if (!fChain) return;
   fChain->Show(entry);
}
int ArtieData::Cut(Long64_t entry)
{
// This function may be called from Loop.
// returns  1 if entry is accepted.
// returns -1 otherwise.
   return 1;
}
#endif // #ifdef ArtieData_cxx

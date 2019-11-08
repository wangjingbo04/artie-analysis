/*************************************************************************
    > File Name: ObjectManager.h
    > Author: Jingbo Wang
    > Mail: jiowang@ucdavis.edu 
    > Created Time: Tue Nov  5 16:57:30 2019
 ************************************************************************/

#ifndef ObjectManager_h 
#define ObjectManager_h

#include <TROOT.h>
#include <TChain.h>
#include <TH1D.h>
#include <TFile.h>
#include <iostream>
#include <vector>

#ifndef ArtieData_h
#define ArtieData_h
#include "ArtieData.C"
#endif

class ObjectManager {
public :  
	TFile *fFile;
	std::vector<TObject*> fObjects;
	
  ObjectManager();
  virtual ~ObjectManager();
  virtual void Initialize();
  virtual void Execute();
  virtual void Finalize();
  void Push(TObject* object);
  TObject* FindObject(TString name);

};

#endif

#ifdef ObjectManager_cxx

ObjectManager::ObjectManager() {
  Initialize();
}

ObjectManager::~ObjectManager() {
	Finalize();
}


#endif // #ifdef ObjectManager_cxx
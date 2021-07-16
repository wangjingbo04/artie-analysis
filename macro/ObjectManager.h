/*************************************************************************
    > File Name: ObjectManager.h
    > Author: Jingbo Wang
    > Mail: jiowang@ucdavis.edu 
    > Created Time: Tue Nov  5 16:57:30 2019
 ************************************************************************/

#ifndef ObjectManager_h 
#define ObjectManager_h

class ObjectManager {
public :  
	TFile* fFile;
	std::vector<TObject*> fObjects;
	
  ObjectManager();
  static ObjectManager* Instance();
  virtual ~ObjectManager();
  virtual void Initialize(TString outputfile,  TString opt);
  virtual void Execute();
  virtual void Finalize();
  void Push(TObject* object);
  TObject* FindObject(TString name);
  TFile* GetFile() {return fFile;};
};

#endif

#ifdef ObjectManager_cxx

ObjectManager::ObjectManager() {

}

ObjectManager::~ObjectManager() {

}


#endif // #ifdef ObjectManager_cxx
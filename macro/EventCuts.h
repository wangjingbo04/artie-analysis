/*************************************************************************
    > File Name: EventCuts.h
    > Author: Jingbo Wang
    > Mail: jiowang@ucdavis.edu 
    > Created Time: Tue Nov  5 16:57:30 2019
 ************************************************************************/


#ifndef EventCuts_h
#define EventCuts_h

#include "Structures.h" 

class EventCuts {
public :  
  EventCuts();
  static EventCuts* Instance();
  virtual ~EventCuts();
  bool CutEvent(ArtieData* evt, Int_t runNo);
  bool CutScalerTimeStamp(ArtieData* evt, Int_t runNo);
  bool Check_Neutron(ArtieData* evt);
  bool Check_Retrigger(ArtieData* evt);
  
//private:
	void Initialize();
	void Finalize();
	void LoadNeutronGate();
	void LoadRetriggerGate();
	void LoadRegionofinterest();
	void AddCut(bool cut);
	ArtieData* fEvt = 0;
	vector<bool> fCuts;
	TCutG* fNeutron_Gate;
	double fx_neutroncut[200];
  double fy_neutroncut[200]; 
  TCutG* fRetrigger_Gate;
	double fx_retriggercut[200];
  double fy_retriggercut[200]; 
  std::map<int, std::vector<Regionofinterest>> fRoimap;
};

#endif

#ifdef EventCuts_cxx

EventCuts::EventCuts() {
	Initialize();
}

EventCuts::~EventCuts() {
	Finalize();
}


#endif // #ifdef EventCuts_cxx

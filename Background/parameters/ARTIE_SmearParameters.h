#ifndef __ARTIESMEARPARS_H
#define __ARTIESMEARPARS_H

#include "TFile.h"
#include "TGraph.h"
#include "TGraphAsymmErrors.h"
#include "TH1.h"
#include "TH2.h"
#include "TMath.h"
#include "TRandom3.h"
#include "TString.h"

#include <fstream>
#include <iostream>
#include <vector>

void SetARTIESmearParameters();

Double_t getTOF1(Double_t ene);
TH1D *getXSecSmeared(TH1D *hxsec);

#endif // __ARTIESMEARPARS_H
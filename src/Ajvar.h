#pragma once
// ajvar: ancient-DNA mitochondrial contamination estimation and endogenous-genome
// inference on the TrailMix hominin mtDNA pangenome.
//
// This class is a *new* vgan subcommand. It reuses the TrailMix engine (mapping,
// RPVG, the tree-placement MCMC) by linking against the existing objects but it
// does not modify any existing command: see Ajvar.cpp for how private TrailMix
// members are reached without editing TrailMix.h.
#include <string>

using namespace std;

class Ajvar {
public:
    Ajvar();
    ~Ajvar();

    string usage() const;
    const int run(int argc, char *argv[], const string &cwdProg);
};

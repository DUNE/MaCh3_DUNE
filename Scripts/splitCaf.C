
#include <iostream>
#include <vector>
#include <algorithm>
#include <random>

#include "TFile.h"
#include "TTree.h"
#include "TKey.h"
#include "TObject.h"

bool writeSample(
    TFile* inputFile,
    TTree* cafTree,
    TTree* weightsTree,
    const std::vector<Long64_t>& entries,
    const char* outputName
)
{
    std::cout << "\nCreating: " << outputName << std::endl;

    TFile* outputFile = TFile::Open(outputName, "RECREATE");

    if (!outputFile || outputFile->IsZombie()) {
        std::cerr << "ERROR creating output file!" << std::endl;
        return false;
    }

    outputFile->cd();

    TTree* newCAF = cafTree->CloneTree(0);
    TTree* newWeights = weightsTree->CloneTree(0);

    if (!newCAF || !newWeights) {
        std::cerr << "ERROR cloning trees!" << std::endl;
        outputFile->Close();
        delete outputFile;
        return false;
    }

    for (Long64_t entry : entries) {

        if (cafTree->GetEntry(entry) <= 0 ||
            weightsTree->GetEntry(entry) <= 0) {

            std::cerr << "ERROR reading entry "
                      << entry << std::endl;

            outputFile->Close();
            delete outputFile;
            return false;
        }

        newCAF->Fill();
        newWeights->Fill();
    }

    TIter next(inputFile->GetListOfKeys());
    TKey* key;

    while ((key = (TKey*)next())) {

        TString name = key->GetName();

        if (name == "cafTree" || name == "weights")
            continue;

        TObject* object = key->ReadObj();

        if (object) {
            outputFile->cd();
            object->Write(name);
            delete object;
        }
    }

    outputFile->cd();

    newCAF->Write("cafTree", TObject::kOverwrite);
    newWeights->Write("weights", TObject::kOverwrite);

    Long64_t cafEntries = newCAF->GetEntries();
    Long64_t weightEntries = newWeights->GetEntries();

    outputFile->Close();
    delete outputFile;

    if (cafEntries != (Long64_t)entries.size() ||
        weightEntries != (Long64_t)entries.size()) {

        std::cerr << "ERROR: Entry count mismatch!"
                  << std::endl;
        return false;
    }

    std::cout << "CAF entries: " << cafEntries << std::endl;
    std::cout << "Weight entries: " << weightEntries << std::endl;

    std::cout << "Successfully written: "
              << outputName << std::endl;

    return true;
}

void splitMC_2(const char* inputName = "merged_decaf.root")
{
    const unsigned int seed = 12345;

    TFile* inputFile = TFile::Open(inputName, "READ");

    if (!inputFile || inputFile->IsZombie()) {
        std::cerr << "ERROR opening input file!" << std::endl;
        return;
    }

    TTree* cafTree = (TTree*)inputFile->Get("cafTree");
    TTree* weightsTree = (TTree*)inputFile->Get("weights");

    if (!cafTree || !weightsTree) {
        std::cerr << "ERROR: Trees not found!" << std::endl;
        inputFile->Close();
        return;
    }

    Long64_t nEntries = cafTree->GetEntries();

    if (weightsTree->GetEntries() != nEntries) {
        std::cerr << "ERROR: Tree entry counts differ!"
                  << std::endl;
        inputFile->Close();
        return;
    }

    std::cout << "\nOriginal MC entries: "
              << nEntries << std::endl;

    std::vector<Long64_t> allEntries(nEntries);

    for (Long64_t i = 0; i < nEntries; ++i)
        allEntries[i] = i;

    std::mt19937_64 rng(seed);

    std::shuffle(
        allEntries.begin(),
        allEntries.end(),
        rng
    );

    std::vector<Long64_t> quarter[4];

    for (int q = 0; q < 4; ++q) {

        Long64_t start = (Long64_t)q * nEntries / 4;
        Long64_t end = (Long64_t)(q + 1) * nEntries / 4;

        for (Long64_t i = start; i < end; ++i)
            quarter[q].push_back(allEntries[i]);

        std::sort(quarter[q].begin(), quarter[q].end());
    }

    std::vector<Long64_t> halfA;
    std::vector<Long64_t> halfB;

    halfA.insert(halfA.end(),
                 quarter[0].begin(), quarter[0].end());

    halfA.insert(halfA.end(),
                 quarter[1].begin(), quarter[1].end());

    halfB.insert(halfB.end(),
                 quarter[2].begin(), quarter[2].end());

    halfB.insert(halfB.end(),
                 quarter[3].begin(), quarter[3].end());

    std::sort(halfA.begin(), halfA.end());
    std::sort(halfB.begin(), halfB.end());

    std::cout << "\n========== ENTRY COUNTS =========="
              << std::endl;

    std::cout << "Original: " << nEntries << std::endl;

    std::cout << "Half A: " << halfA.size() << std::endl;
    std::cout << "Half B: " << halfB.size() << std::endl;

    for (int q = 0; q < 4; ++q) {
        std::cout << "Quarter " << q + 1 << ": "
                  << quarter[q].size() << std::endl;
    }

    if (!writeSample(
        inputFile, cafTree, weightsTree,
        halfA, "MC_50percentA.root"))
        return;

    if (!writeSample(
        inputFile, cafTree, weightsTree,
        halfB, "MC_50percentB.root"))
        return;

    const char* names[4] = {
        "MC_25percent1.root",
        "MC_25percent2.root",
        "MC_25percent3.root",
        "MC_25percent4.root"
    };

    for (int q = 0; q < 4; ++q) {

        if (!writeSample(
            inputFile,
            cafTree,
            weightsTree,
            quarter[q],
            names[q]))
            return;
    }

    std::cout << "\n========== COMPLETE =========="
              << std::endl;

    std::cout << "Original entries: " << nEntries << std::endl;

    std::cout << "Total half entries: "
              << halfA.size() + halfB.size() << std::endl;

    std::cout << "Total quarter entries: "
              << quarter[0].size() +
                 quarter[1].size() +
                 quarter[2].size() +
                 quarter[3].size() << std::endl;

    std::cout << "Random seed: " << seed << std::endl;

    std::cout << "\nNo event weights have been rescaled."
              << std::endl;

    inputFile->Close();
}


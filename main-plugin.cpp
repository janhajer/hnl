// Example of the plugin libHNL with Pythia alone (no code of this library): reads a command file (hnl.cmnd), generates
// events and counts the HNLs and their parents.
// plugin <command file> [events]
#include <iostream>
#include <map>

#include "Pythia8/Pythia.h"

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cout << "usage: plugin <command file> [events]\n";
        return 1;
    }
    Pythia8::Pythia pythia;
    if (!pythia.readFile(argv[1]) || !pythia.init()) return 1;
    int events = argc > 2 ? std::stoi(argv[2]) : pythia.mode("Main:numberOfEvents");
    int id_N = 9900016, hnls = 0;
    std::map<int, int> parents;
    for (int i = 0; i < events; ++i) {
        if (!pythia.next()) continue;
        for (int j = 0; j < pythia.event.size(); ++j) if (pythia.event[j].idAbs() == id_N && pythia.event[pythia.event[j].mother1()].idAbs() != id_N) {
            ++hnls;
            ++parents[pythia.event[pythia.event[j].mother1()].idAbs()];
        }
    }
    pythia.stat();
    std::cout << hnls << " HNLs in " << events << " events; parents:";
    for (auto [id, n] : parents) std::cout << " " << id << " (" << n << ")";
    std::cout << "\n";
}

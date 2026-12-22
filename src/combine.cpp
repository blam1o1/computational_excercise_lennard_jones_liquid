// Combines finished transport jobs that differ only in their seed, e.g. a direct run split into several.
// Usage: ./bin/combine <input file> <output prefix> <run prefix 1> [<run prefix 2> ...]
//
// The input file is that of any one of the jobs. Every snapshot/block of every job counts as one
// independent estimate, exactly as if they had come from a single run. The analysis windows
// (fit_start, fit_end, visc_cutoff) are taken from the input file, so giving one run and an edited
// input file also re-analyses it without a new simulation.

#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#include "../include/params.h"
#include "../include/transport.h"


int main(int argc, char* argv[]) {
    try {
        if (argc < 4) {
            std::cerr << "Usage: combine <input file> <output prefix> <run prefix 1> [<run prefix 2> ...]\n";
            return 1;
        }
        Params p = read_params(argv[1]);
        p.output_prefix = argv[2];
        check_params(p);
        if (p.mode != "transport") throw std::runtime_error("the input file must have mode = transport");
        combine_runs(p, std::vector<std::string>(argv + 3, argv + argc));
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }
    return 0;
}

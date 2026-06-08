#include "MomentumGenerator.h"
#include <random>
#include <cmath>

std::vector<double> generateLogMomenta(size_t numPoints, double pMin, double pMax) {
    std::vector<double> momenta;
    momenta.reserve(numPoints); // Memory reservation for efficiency

    std::random_device rd;
    std::mt19937 gen(rd());

    // Generate logarithmically spaced momenta
    std::uniform_real_distribution<double> dist(std::log10(pMin), std::log10(pMax));

    for (size_t i=0; i < numPoints; ++i) {
        double exponent = dist(gen);
        momenta.push_back(std::pow(10.0, exponent)); // transform back to linear scale
    }

    return momenta;
}

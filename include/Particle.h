#ifndef PARTICLE_H
#define PARTICLE_H

struct Particle {
    double mass;
    double momentum;
    int pdgCode;
    double dedx;

    double getBetaGamma() const {
        return momentum / mass;
    }
};
double calculateBetheBloch(double p, double mass);
double calculateDEDX(double p, double mass);
double assignMass(double randomRoll, int& outCode);
#endif // PARTICLE_H
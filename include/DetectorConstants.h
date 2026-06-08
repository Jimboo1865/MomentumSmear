#ifndef DETECTOR_CONSTANTS_H
#define DETECTOR_CONSTANTS_H

namespace TPC {
    //P10 Gas (90% AR, 10% CH4)
    const double Z = 15.8;
    const double A= 37.56;
    const double I = 176.0e-9; //GeV

    //Sternheimer Density Correction
    const double Cbar = 11.58;
    const double x0 = 1.74;
    const double x1 = 4.14;
    const double m_dens = 3.32;

    //Arbitary Scale Factor
    const double scaleFactor = 1.125;
}
#endif

#include <iostream>
#include <fstream>
#include <vector>
#include <cmath>
#include <iomanip>

#include "Garfield/MediumMagboltz.hh"
#include "Garfield/ComponentAnalyticField.hh"
#include "Garfield/Sensor.hh"
#include "Garfield/TrackHeed.hh"
#include "Garfield/AvalancheMicroscopic.hh"

using namespace Garfield;

int main() {

    // =====================================================
    // 1. GAS: Ar/CO2 70:30
    // =====================================================
    MediumMagboltz gas;
    gas.LoadGasFile("ar_80_co2_20_1e6.gas");
 gas.EnablePenningTransfer(0.54, 0., "ar");
    // =====================================================
    // 2. STRAW GEOMETRY (cm)
    // =====================================================
    const double rWire = 15.e-4;       // Anode radius: 15 microns
    const double rTube = 0.497986 / 2.; // Straw inner radius (cm)

    const double rTrack = 0.2;         // Muon track offset (cm)
    const double vCathode = 0.;

    // =====================================================
    // 3. VOLTAGE SCAN
    // =====================================================
    const int vStart = 1200;
    const int vEnd   = 1750;
    const int vStep  = 50;

    const int nEvents = 5;

    // =====================================================
    // 4. OUTPUT FILE
    // =====================================================
    std::ofstream outfile("/home/swathi/garfieldpp/build/gain_Ar_CO2_80_20_penning_5mm_500.dat");

    if (!outfile) {
        std::cerr << "Error opening output file.\n";
        return 1;
    }

    outfile << "# Voltage_V  Mean_event_gain  Standard_error  Overall_gain\n";
    outfile << std::fixed << std::setprecision(6);

    // =====================================================
    // 5. VOLTAGE LOOP
    // =====================================================
    for (int vAnode = vStart; vAnode <= vEnd; vAnode += vStep) {

        std::vector<double> eventGains;

        double totalAvalancheElectrons = 0.;
        double totalPrimaryElectrons = 0.;

        // =================================================
        // 6. FIELD COMPONENT
        // =================================================
        ComponentAnalyticField cmp;

        cmp.AddWire(0., 0., 2*rWire, vAnode, "anode");
        cmp.AddTube(rTube, vCathode, 0, "cathode");

        cmp.SetMedium(&gas);

        // =================================================
        // 7. SENSOR
        // =================================================
        Sensor sensor;
        sensor.AddComponent(&cmp);

        // =================================================
        // 8. MICROSCOPIC AVALANCHE
        // =================================================
        AvalancheMicroscopic avalanche;
        avalanche.SetSensor(&sensor);

        // =================================================
        // 9. HEED TRACK
        // =================================================
        TrackHeed track;
        track.SetSensor(&sensor);
        track.SetParticle("muon");
        track.SetMomentum(1.e9);  // 1 GeV/c

        // Track through straw, along x direction.
        const double halfLength =
            sqrt(rTube * rTube - rTrack * rTrack);

        const double xStart = -halfLength + 1.e-4;
       // const double trackLength = 2. * halfLength - 2.e-4;

        // =================================================
        // 10. TEN MUON EVENTS
        // =================================================
        for (int event = 0; event < nEvents; event++) {

            int nPrimaryElectrons = 0;
            double eventAvalancheElectrons = 0.;

            track.NewTrack(xStart, rTrack, 0.,
                           0., 1., 0., 0.);

            // ------------------------------------------------
            // HEED CLUSTERS
            // ------------------------------------------------
            double xc, yc, zc, tc;
            int nElectrons;
            double ec, extra;

            while (track.GetCluster(xc, yc, zc, tc,
                                   nElectrons, ec, extra)) {

                // ------------------------------------------------
                // PRIMARY ELECTRONS
                // ------------------------------------------------
                for (int i = 0; i < nElectrons; i++) {

                    double xe, ye, ze, te;
                    double ee, dxe, dye, dze;

                    track.GetElectron(i, xe, ye, ze, te,
                                      ee, dxe, dye, dze);

                    nPrimaryElectrons++;

                    // ------------------------------------------------
                    // ELECTRON AVALANCHE
                    // ------------------------------------------------
                    avalanche.AvalancheElectron(xe, ye, ze, te,
                                              ee, dxe, dye, dze);

                    int ne = 0, ni = 0;
                    avalanche.GetAvalancheSize(ne, ni);

                    if (ne > 0) {
                        eventAvalancheElectrons += ne;
                    }
                }
            }

            // =================================================
            // 11. EVENT GAIN
            // =================================================
            if (nPrimaryElectrons > 0) {

                const double eventGain =
                    eventAvalancheElectrons / nPrimaryElectrons;

                eventGains.push_back(eventGain);

                totalAvalancheElectrons += eventAvalancheElectrons;
                totalPrimaryElectrons += nPrimaryElectrons;
            }

            std::cout << "Voltage: " << vAnode
                      << " V | Event: " << event + 1
                      << " | Primary: " << nPrimaryElectrons
                      << " | Avalanche: "
                      << eventAvalancheElectrons
                      << std::endl;
        }

        // =====================================================
        // 12. STATISTICS
        // =====================================================
        const int nValidEvents = eventGains.size();

        if (nValidEvents == 0 || totalPrimaryElectrons == 0.) {
            std::cout << "No valid events at " << vAnode << " V.\n";
            continue;
        }

        // -----------------------------------------------------
        // Mean event gain
        // -----------------------------------------------------
        double meanGain = 0.;

        for (double g : eventGains) {
            meanGain += g;
        }

        meanGain /= nValidEvents;

        // -----------------------------------------------------
        // Sample variance and standard deviation
        // -----------------------------------------------------
        double variance = 0.;

        for (double g : eventGains) {
            variance += (g - meanGain) * (g - meanGain);
        }

        if (nValidEvents > 1) {
            variance /= (nValidEvents - 1);
        }

        const double standardDeviation = sqrt(variance);

        // -----------------------------------------------------
        // Standard error of mean
        // -----------------------------------------------------
        const double standardError =
            standardDeviation / sqrt(static_cast<double>(nValidEvents));

        // -----------------------------------------------------
        // Overall gain (electron weighted)
        // -----------------------------------------------------
        const double overallGain =
            totalAvalancheElectrons / totalPrimaryElectrons;

        // =====================================================
        // 13. WRITE DATA
        // =====================================================
        outfile << vAnode << " "
                << meanGain << " "
                << standardError << " "
                << overallGain << "\n";

        std::cout << "\n===== " << vAnode << " V =====\n";
        std::cout << "Mean event gain : " << meanGain << "\n";
        std::cout << "Standard error  : " << standardError << "\n";
        std::cout << "Overall gain    : " << overallGain << "\n\n";
    }

    outfile.close();

    std::cout << "\nData saved in /home/swathi/garfieldpp/build/gain_Ar_CO2_80_20_5muon.dat\n";

    return 0;
}
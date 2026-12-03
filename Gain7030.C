#include <iostream>
#include <fstream>
#include <string>
#include <vector>
#include <cmath>

#include <TApplication.h>
#include <TCanvas.h>
#include <TGraphErrors.h>
#include <TLegend.h>
#include <TROOT.h>

#include "Garfield/TrackHeed.hh"
#include "Garfield/MediumMagboltz.hh"
#include "Garfield/ComponentAnalyticField.hh"
#include "Garfield/Sensor.hh"
#include "Garfield/AvalancheMicroscopic.hh"

int main(int argc, char* argv[]) {

    gROOT->SetBatch(kTRUE);
    TApplication app("GasGain", &argc, argv);

    // --------------------------------------------------
    // 1. Detector geometry (dimensions in cm)
    // --------------------------------------------------

    const double rWire = 15.e-4;          // Anode radius: 15 micrometres
    const double rTube = 0.497986 / 2.;   // Tube inner radius
    const double vCathode = 0.;

    // --------------------------------------------------
    // 2. Voltage scan
    // --------------------------------------------------

    const int nVoltages =1100;
    const double vStart = 1900.;
    const double vStep = 50.;

    // Start with 10 events.
    // Increase gradually after checking the results.
    const int nEvents = 50;

    // --------------------------------------------------
    // 3. Muon track settings
    // --------------------------------------------------

    const double muonMomentum = 1.e9;  // 1 GeV/c

    const double rTrack = 0.05;

    const double xStart =
        -std::sqrt(rTube * rTube - rTrack * rTrack) + 1.e-4;

    const double trackLength =
        2. * std::sqrt(rTube * rTube - rTrack * rTrack) - 2.e-4;

    // --------------------------------------------------
    // 4. Gas-table filenames
    // --------------------------------------------------

    const std::vector<std::string> gasFiles = {
        "ar_70_co2_30_1e6.gas",
        "ar_80_co2_20_1e6.gas",
        "ar_70_ch4_30_1e6.gas",
        "ar_70_co2_27_o2_3_1e6.gas"
    };

    const std::vector<std::string> gasNames = {
        "Ar/CO2 70:30",
        "Ar/CO2 80:20",
        "Ar/CH4 70:30",
        "Ar/CO2/O2 70:27:3"
    };

    const std::vector<std::string> dataFiles = {
        "gain_Ar_CO2_70_30.dat",
        "gain_Ar_CO2_80_20.dat",
        "gain_Ar_CH4_70_30.dat",
        "gain_Ar_CO2_O2_70_27_3.dat"
    };

    // Graphs with statistical error bars.
    TGraphErrors graphs[4];

    bool gasLoaded[4] = {false, false, false, false};

    // --------------------------------------------------
    // 5. Repeat the scan for each gas mixture
    // --------------------------------------------------

    for (int ig = 0; ig < 4; ++ig) {

        std::cout << "\n====================================\n";
        std::cout << "Gas: " << gasNames[ig] << "\n";
        std::cout << "====================================\n";

        Garfield::MediumMagboltz gas;

        if (!gas.LoadGasFile(gasFiles[ig])) {

            std::cerr << "ERROR: Cannot load "
                      << gasFiles[ig] << "\n";

            continue;
        }

        gasLoaded[ig] = true;

        graphs[ig].SetName(
            ("gain_" + std::to_string(ig)).c_str()
        );

        graphs[ig].SetTitle(gasNames[ig].c_str());

        std::ofstream out(dataFiles[ig]);

        if (!out) {

            std::cerr << "ERROR: Cannot create "
                      << dataFiles[ig] << "\n";

            gasLoaded[ig] = false;
            continue;
        }

        out << "# Voltage_V  Mean_event_gain  "
            << "Standard_error  Overall_gain\n";

        // --------------------------------------------------
        // Voltage loop: 1500, 1600, ... 2300 V
        // --------------------------------------------------

        for (int iv = 0; iv < nVoltages; ++iv) {

            const double vAnode = vStart + iv * vStep;

            std::cout << "\n------------------------------------\n";
            std::cout << "Anode voltage = " << vAnode << " V\n";
            std::cout << "------------------------------------\n";

            // --------------------------------------------------
            // 6. Build electric field for this voltage
            // --------------------------------------------------

            Garfield::ComponentAnalyticField cmp;

            cmp.SetMedium(&gas);

            cmp.AddWire(
                0., 0., 2. * rWire,
                vAnode, "anode"
            );

            cmp.AddTube(
                rTube, vCathode, 0, "cathode"
            );

            Garfield::Sensor sensor;

            sensor.AddComponent(&cmp);
            sensor.AddElectrode(&cmp, "anode");

            // --------------------------------------------------
            // 7. Variables for gain calculation
            // --------------------------------------------------

            double sumGain = 0.;
            double sumGainSquared = 0.;

            int completedEvents = 0;

            long long totalPrimaryElectrons = 0;
            long long totalAvalancheElectrons = 0;

            // --------------------------------------------------
            // 8. Simulate independent muon tracks using HEED
            // --------------------------------------------------

            for (int ie = 0; ie < nEvents; ++ie) {

                std::cout << "\nMuon event "
                          << ie + 1 << "/" << nEvents << "\n";

                // Create a new HEED track for each event.
                Garfield::TrackHeed track(&sensor);

                track.SetParticle("muon");
                track.SetMomentum(muonMomentum);

                track.NewTrack(
                    xStart,
                    rTrack,
                    0.,
                    0.,
                    1., 0., 0.,
                    trackLength
                );

                long long eventPrimaryElectrons = 0;
                long long eventAvalancheElectrons = 0;

                // --------------------------------------------------
                // 9. Loop over HEED ionisation clusters
                // --------------------------------------------------

                for (const auto& cluster : track.GetClusters()) {

                    // Loop over all primary electrons in each cluster.
                    for (const auto& el : cluster.electrons) {

                        eventPrimaryElectrons++;

                        // Each HEED electron starts its own avalanche.
                        Garfield::AvalancheMicroscopic aval;

                        aval.SetSensor(&sensor);

                        int ne = 0;
                        int ni = 0;

                        const bool ok = aval.AvalancheElectron(
                            el.x,
                            el.y,
                            el.z,
                            el.t,
                            el.e,
                            el.dx,
                            el.dy,
                            el.dz
                        );

                        if (ok) {
                            aval.GetAvalancheSize(ne, ni);
                        }

                        eventAvalancheElectrons += ne;
                    }
                }

                // --------------------------------------------------
                // 10. Accumulate totals over muon events
                // --------------------------------------------------

                totalPrimaryElectrons += eventPrimaryElectrons;

                totalAvalancheElectrons += eventAvalancheElectrons;

                // Calculate gain for this muon event.
                if (eventPrimaryElectrons > 0) {

                    const double eventGain =
                        static_cast<double>(eventAvalancheElectrons) /
                        eventPrimaryElectrons;

                    sumGain += eventGain;

                    sumGainSquared += eventGain * eventGain;

                    completedEvents++;

                    std::cout << "Primary electrons = "
                              << eventPrimaryElectrons << "\n";

                    std::cout << "Avalanche electrons = "
                              << eventAvalancheElectrons << "\n";

                    std::cout << "Event gain = "
                              << eventGain << "\n";
                }
                else {

                    std::cout << "No primary electrons in this event.\n";
                }
            }

            // --------------------------------------------------
            // 11. Calculate mean event gain and standard error
            // --------------------------------------------------

            if (completedEvents == 0) {

                std::cerr << "No muon events produced primary electrons.\n";

                out << vAnode << " 0 0 0\n";
                continue;
            }

            const double meanGain =
                sumGain / completedEvents;

            double variance = 0.;

            if (completedEvents > 1) {

                variance =
                    (sumGainSquared -
                     sumGain * sumGain / completedEvents) /
                    (completedEvents - 1);

                if (variance < 0.) {
                    variance = 0.;
                }
            }

            const double standardError =
                completedEvents > 1
                ? std::sqrt(variance / completedEvents)
                : 0.;

            // --------------------------------------------------
            // 12. Calculate overall gain
            // --------------------------------------------------

            double overallGain = 0.;

            if (totalPrimaryElectrons > 0) {

                overallGain =
                    static_cast<double>(totalAvalancheElectrons) /
                    totalPrimaryElectrons;
            }

            // --------------------------------------------------
            // 13. Store results in ROOT graph and data file
            // --------------------------------------------------

            graphs[ig].SetPoint(
                iv,
                vAnode,
                meanGain
            );

            graphs[ig].SetPointError(
                iv,
                0.,
                standardError
            );

            out << vAnode << " "
                << meanGain << " "
                << standardError << " "
                << overallGain << "\n";

            // --------------------------------------------------
            // 14. Print results
            // --------------------------------------------------

            std::cout << "\n========== RESULTS ==========\n";

            std::cout << "Voltage = "
                      << vAnode << " V\n";

            std::cout << "Completed muon events = "
                      << completedEvents << "\n";

            std::cout << "Total primary electrons = "
                      << totalPrimaryElectrons << "\n";

            std::cout << "Total avalanche electrons = "
                      << totalAvalancheElectrons << "\n";

            std::cout << "Mean event gain = "
                      << meanGain << " +/- "
                      << standardError << "\n";

            std::cout << "Overall gain = "
                      << overallGain << "\n";

            std::cout << "==============================\n";
        }

        out.close();
    }

    // --------------------------------------------------
    // 15. Plot all four gas mixtures
    // --------------------------------------------------

    TCanvas canvas(
        "cGasGain",
        "Gas gain versus anode voltage",
        900, 650
    );

    canvas.SetLogy(1);

    TLegend legend(0.55, 0.65, 0.88, 0.88);

    bool firstGraph = true;

    for (int ig = 0; ig < 4; ++ig) {

        if (!gasLoaded[ig]) {
            continue;
        }

        graphs[ig].SetTitle(
            "Gas gain versus anode voltage;"
            "Anode voltage (V);"
            "Mean event gain"
        );

        graphs[ig].SetLineColor(ig + 2);
        graphs[ig].SetMarkerColor(ig + 2);

        graphs[ig].SetLineWidth(2);
        graphs[ig].SetMarkerStyle(20 + ig);

        if (firstGraph) {

            graphs[ig].SetMinimum(1.e0);
            graphs[ig].SetMaximum(1.e6);

            graphs[ig].Draw("ALP");

            firstGraph = false;
        }
        else {

            graphs[ig].Draw("LP SAME");
        }

        legend.AddEntry(
            &graphs[ig],
            gasNames[ig].c_str(),
            "lp"
        );
    }

    if (!firstGraph) {

        legend.Draw();

        canvas.SaveAs(
            "gas_gain_comparison_all_4_HEED.png"
        );
    }
    else {

        std::cerr << "No gas tables were loaded. "
                  << "No comparison graph was created.\n";
    }

    return 0;
}

// Propagates an orbit for one day with two-body gravity and J2, and plots the change in its orbital elements with VTK.
// Run it from the project root (./build/viewer), because it saves the plot to build/elements.png.
// Scroll to zoom, drag to move, press q to close.
#include <cmath>
#include <cstddef>
#include <iostream>
#include <numbers>
#include <string>
#include <vector>

#include <Eigen/Dense>

#include <vtkAxis.h>
#include <vtkChart.h>
#include <vtkChartLegend.h>
#include <vtkChartMatrix.h>
#include <vtkContextScene.h>
#include <vtkContextView.h>
#include <vtkDoubleArray.h>
#include <vtkNew.h>
#include <vtkPNGWriter.h>
#include <vtkPen.h>
#include <vtkPlot.h>
#include <vtkRenderWindow.h>
#include <vtkRenderWindowInteractor.h>
#include <vtkRenderer.h>
#include <vtkTable.h>
#include <vtkVector.h>
#include <vtkWindowToImageFilter.h>

#include "orbit/constants.h"
#include "orbit/elements.h"
#include "orbit/propagator.h"

using namespace orbit;

// Change from start to angle [deg], between -180 and 180. Both angles are in radians.
static double angleChangeDeg(double angle, double start) {
    const double change = std::remainder(angle - start, 2.0 * std::numbers::pi);  // [rad] removes full turns
    return change / deg2rad(1.0);
}

// Copies values into a new column of the table
static void addColumn(vtkTable* table, const std::string& name, const std::vector<double>& values) {
    vtkNew<vtkDoubleArray> column;
    column->SetName(name.c_str());
    for (const double value : values) {
        column->InsertNextValue(value);
    }
    table->AddColumn(column);
}

// Draws y against x as a line in one chart, and returns the line so its style can be changed
static vtkPlot* drawLine(vtkChart* chart,
                         const std::vector<double>& x,
                         const std::vector<double>& y,
                         const std::string& xLabel,
                         const std::string& yLabel) {
    vtkNew<vtkTable> table;
    addColumn(table, xLabel, x);
    addColumn(table, yLabel, y);

    vtkPlot* line = chart->AddPlot(vtkChart::LINE);
    line->SetInputData(table, 0, 1);   // column 0 is x, column 1 is y
    line->SetColorF(0.0, 0.45, 0.74);  // [-] red, green and blue, from 0 to 1
    line->SetWidth(2.0f);              // [pixels]

    chart->GetAxis(vtkAxis::BOTTOM)->SetTitle(xLabel);
    chart->GetAxis(vtkAxis::LEFT)->SetTitle(yLabel);
    return line;
}

// Saves what the window shows as a PNG image, and returns false if the file could not be written
static bool savePNG(vtkRenderWindow* window, const std::string& fileName) {
    vtkNew<vtkWindowToImageFilter> image;
    image->SetInput(window);
    image->ReadFrontBufferOff();  // read the drawn image, not the screen, so other windows never appear in it

    vtkNew<vtkPNGWriter> writer;
    writer->SetFileName(fileName.c_str());
    writer->SetInputConnection(image->GetOutputPort());
    writer->Write();
    return writer->GetErrorCode() == 0;
}

int main() {
    const GravityModel& earth = earthEGM96;  // mu, Re and J2 from one model

    // Starting orbit, the same as in elements_csv.cpp
    const double a = 7000.0;  // [km]
    const double ecc = 0.01;  // [-]
    const double inc = deg2rad(50.0);
    const double argPeriapsis = deg2rad(30.0);
    const double raan = deg2rad(40.0);
    const double trueAnomaly = deg2rad(50.0);
    const OE oe(a, ecc, inc, argPeriapsis, raan, trueAnomaly, earth.mu);

    State s0;  // [km, km/s] position then velocity, in ECI
    s0 << oe.r_ECI(), oe.v_ECI();

    // Propagate with two-body gravity and J2
    const double tEnd = 86400.0;  // [s] one day
    const double dt = 60.0;       // [s] time between points
    const Trajectory path = propagateRKF78Path(s0, earth.mu, earth.Re, earth.J2, tEnd, dt);

    // First-order J2 drift of the node: dRAAN/dt = -1.5 * n * J2 * (Re / p)^2 * cos(inc)
    // It expects mean elements, and these are osculating (instantaneous), so a small difference is normal
    const double raanRate =
        -1.5 * oe.meanMotion() * earth.J2 * std::pow(earth.Re / oe.p, 2) * std::cos(oe.inc);  // [rad/s]

    // Change in the elements since the start
    const double secondsPerHour = 3600.0;
    std::vector<double> hours;              // [h]
    std::vector<double> deltaA;             // [km]
    std::vector<double> deltaEcc;           // [-]
    std::vector<double> deltaInc;           // [deg]
    std::vector<double> deltaArgPeriapsis;  // [deg]
    std::vector<double> deltaRAAN;          // [deg]
    std::vector<double> driftRAAN;          // [deg] first-order J2
    for (std::size_t i = 0; i < path.t.size(); i++) {
        const Eigen::Vector3d rPath = path.s[i].head<3>();
        const Eigen::Vector3d vPath = path.s[i].tail<3>();
        const OE oePath = state2OE(rPath, vPath, earth.mu);
        hours.push_back(path.t[i] / secondsPerHour);
        deltaA.push_back(oePath.a - oe.a);
        deltaEcc.push_back(oePath.ecc - oe.ecc);
        deltaInc.push_back(angleChangeDeg(oePath.inc, oe.inc));
        deltaArgPeriapsis.push_back(angleChangeDeg(oePath.argPeriapsis, oe.argPeriapsis));
        deltaRAAN.push_back(angleChangeDeg(oePath.raan, oe.raan));
        driftRAAN.push_back(raanRate * path.t[i] / deg2rad(1.0));
    }

    std::cout << "RAAN change: " << deltaRAAN.back() << " deg, first-order J2: " << driftRAAN.back() << " deg\n";

    // Window with one column of charts
    const int width = 800;     // [pixels]
    const int height = 900;    // [pixels]
    const int chartCount = 5;  // rows of charts
    vtkNew<vtkContextView> view;
    view->GetRenderer()->SetBackground(1.0, 1.0, 1.0);  // white
    view->GetRenderWindow()->SetSize(width, height);
    view->GetRenderWindow()->SetWindowName("Orbit viewer");

    vtkNew<vtkChartMatrix> charts;
    charts->SetSize(vtkVector2i(1, chartCount));  // columns, rows
    charts->SetBorders(80, 60, 20, 20);           // [pixels] left, bottom, right, top
    charts->SetGutter(vtkVector2f(0.0f, 40.0f));  // [pixels] space between columns, rows
    view->GetScene()->AddItem(charts);

    // Row 0 is at the bottom and only has xLabel
    drawLine(charts->GetChart(vtkVector2i(0, 4)), hours, deltaA, "", "Change in a (km)");
    drawLine(charts->GetChart(vtkVector2i(0, 3)), hours, deltaEcc, "", "Change in e (-)");
    drawLine(charts->GetChart(vtkVector2i(0, 2)), hours, deltaInc, "", "Change in i (deg)");
    drawLine(charts->GetChart(vtkVector2i(0, 1)), hours, deltaArgPeriapsis, "", "Change in argp (deg)");

    // RAAN chart: two lines and a legend
    vtkChart* raanChart = charts->GetChart(vtkVector2i(0, 0));
    vtkPlot* raanLine = drawLine(raanChart, hours, deltaRAAN, "Time (hours)", "Change in RAAN (deg)");
    raanLine->SetLabel("RKF7(8)");

    vtkPlot* driftLine = drawLine(raanChart, hours, driftRAAN, "Time (hours)", "Change in RAAN (deg)");
    driftLine->SetLabel("first-order J2");
    driftLine->SetColorF(0.85, 0.33, 0.10);  // orange
    driftLine->GetPen()->SetLineType(vtkPen::DASH_LINE);

    raanChart->SetShowLegend(true);
    raanChart->GetLegend()->SetHorizontalAlignment(vtkChartLegend::LEFT);
    raanChart->GetLegend()->SetVerticalAlignment(vtkChartLegend::BOTTOM);

    view->GetRenderWindow()->Render();  // draw once

    const std::string fileName = "build/elements.png";
    if (savePNG(view->GetRenderWindow(), fileName)) {
        std::cout << "saved the plot to " << fileName << "\n";
    } else {
        std::cerr << "could not write " << fileName << "\n";
    }

    view->GetInteractor()->Start();  // wait for the mouse and keyboard until the window is closed
}

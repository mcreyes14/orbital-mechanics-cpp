// Propagates an orbit for one day with two-body gravity and J2, and plots the change in its orbital elements with VTK.
// Scroll to zoom, drag to move, press q to close.
#include <cmath>
#include <cstddef>
#include <iostream>
#include <string>
#include <vector>

#include <Eigen/Dense>

#include <vtkAxis.h>
#include <vtkChart.h>
#include <vtkChartMatrix.h>
#include <vtkContextScene.h>
#include <vtkContextView.h>
#include <vtkDoubleArray.h>
#include <vtkNew.h>
#include <vtkPlot.h>
#include <vtkRenderWindow.h>
#include <vtkRenderWindowInteractor.h>
#include <vtkRenderer.h>
#include <vtkTable.h>
#include <vtkVector.h>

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

// Draws y against x as a line in one chart
static void drawLine(vtkChart* chart,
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

    // Change in the elements since the start
    const double secondsPerHour = 3600.0;
    std::vector<double> hours;              // [h]
    std::vector<double> deltaA;             // [km]
    std::vector<double> deltaEcc;           // [-]
    std::vector<double> deltaInc;           // [deg]
    std::vector<double> deltaArgPeriapsis;  // [deg]
    std::vector<double> deltaRAAN;          // [deg]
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
    }

    std::cout << "RAAN change: " << deltaRAAN.back()
              << " deg\n";  // print the change in raan after one day, for testing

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
    drawLine(charts->GetChart(vtkVector2i(0, 0)), hours, deltaRAAN, "Time (hours)", "Change in raan (deg)");

    view->GetRenderWindow()->Render();  // draw once
    view->GetInteractor()->Start();     // wait for the mouse and keyboard until the window is closed
}

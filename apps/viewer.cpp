// Opens an empty window with VTK. Drag to rotate, scroll to zoom, press q to close.
#include <vtkInteractorStyleTrackballCamera.h>
#include <vtkNew.h>
#include <vtkRenderWindow.h>
#include <vtkRenderWindowInteractor.h>
#include <vtkRenderer.h>

int main() {
    // Window size
    const int width = 1000;  // [pixels]
    const int height = 700;  // [pixels]

    // Scene: what is drawn, and its background color
    vtkNew<vtkRenderer> renderer;
    renderer->SetBackground(0.05, 0.05, 0.10);  // [-] red, green and blue, from 0 to 1

    // Window: where the scene is shown
    vtkNew<vtkRenderWindow> window;
    window->SetSize(width, height);
    window->SetWindowName("Orbit viewer");
    window->AddRenderer(renderer);

    // Mouse and keyboard
    vtkNew<vtkRenderWindowInteractor> interactor;
    vtkNew<vtkInteractorStyleTrackballCamera> mouseStyle;
    interactor->SetInteractorStyle(mouseStyle);
    interactor->SetRenderWindow(window);

    window->Render();     // draw once
    interactor->Start();  // wait for the mouse and keyboard until the window is closed
}

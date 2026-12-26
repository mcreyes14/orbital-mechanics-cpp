#include <cmath>
#include <iostream>
#include <string>
using namespace std;
int failures = 0;

void check(const string& name, double err, double tol ){
    if (abs(err) <= tol){
        cout << name << ": PASS, with err: " << err << endl;
    } else {
        cout << name << ": FAIL, with err: " << err << endl;
        failures += 1;
    }
}

int main(){

    check("passes", 0.0, 1e-12);
    check("fails on purpose", 1.0, 1e-12);
    
    return failures > 0 ? 1 : 0;
}

#include "orbit/body_constants.h"

#include <stdexcept>
#include <string>

#include "SpiceUsr.h"

namespace orbit {

// Longest SPICE error message is 1840 characters, plus 1 for the end-of-string mark
static constexpr SpiceInt maxMessageLength = 1841;

// Makes SPICE report errors, instead of printing them and stopping the program
static void setSpiceErrorMode() {
    SpiceChar action[] = "RETURN";
    SpiceChar output[] = "NONE";
    erract_c("SET", 0, action);
    errprt_c("SET", 0, output);
}

// Turns a SPICE error into a C++ exception
static void throwIfSpiceFailed() {
    if (failed_c()) {
        SpiceChar message[maxMessageLength];
        getmsg_c("LONG", maxMessageLength, message);
        reset_c();  // clear the error, or every later SPICE call is skipped
        throw std::runtime_error(message);
    }
}

void loadKernel(const std::string& path) {
    setSpiceErrorMode();

    furnsh_c(path.c_str());

    throwIfSpiceFailed();
}

double bodyGM(const std::string& body) {
    setSpiceErrorMode();

    SpiceInt count = 0;
    SpiceDouble gm = 0.0;
    bodvrd_c(body.c_str(), "GM", 1, &count, &gm);

    throwIfSpiceFailed();

    return gm;
}

}  // namespace orbit

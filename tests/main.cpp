#include <cmath>
#include <cstdio>
#include <cstring>
#include <vector>

#include "test.hpp"

namespace mtest {

namespace {
int g_failures = 0;
}

std::vector<Case>& registry() {
    static std::vector<Case> cases;
    return cases;
}

void check(bool ok, const char* expr, const char* file, int line) {
    if (ok) return;
    ++g_failures;
    std::printf("  FAIL %s:%d: %s\n", file, line, expr);
}

void check_near(double a, double b, double tol, const char* expr, const char* file, int line) {
    if (std::fabs(a - b) <= tol) return;
    ++g_failures;
    std::printf("  FAIL %s:%d: %s (%.12g vs %.12g, tol %.3g)\n", file, line, expr, a, b, tol);
}

}  // namespace mtest

// Runs every test whose name starts with the optional argument.
int main(int argc, char** argv) {
    const char* prefix = argc > 1 ? argv[1] : "";
    int ran = 0;
    for (const mtest::Case& c : mtest::registry()) {
        if (std::strncmp(c.name, prefix, std::strlen(prefix)) != 0) continue;
        std::printf("[ run ] %s\n", c.name);
        std::fflush(stdout);
        c.fn();
        ++ran;
    }
    if (ran == 0) {
        std::printf("no test matches '%s'\n", prefix);
        return 1;
    }
    std::printf("%d tests, %d failed checks\n", ran, mtest::g_failures);
    return mtest::g_failures == 0 ? 0 : 1;
}

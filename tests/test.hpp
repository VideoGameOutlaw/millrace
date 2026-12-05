// Minimal test registry: TEST(name) { CHECK(...); }
#pragma once

#include <vector>

namespace mtest {

struct Case {
    const char* name;
    void (*fn)();
};

std::vector<Case>& registry();
void check(bool ok, const char* expr, const char* file, int line);
void check_near(double a, double b, double tol, const char* expr, const char* file, int line);

struct Registrar {
    Registrar(const char* name, void (*fn)()) {
        Case c;
        c.name = name;
        c.fn = fn;
        registry().push_back(c);
    }
};

}  // namespace mtest

#define TEST(name)                                        \
    static void name();                                   \
    static const mtest::Registrar reg_##name(#name, name); \
    static void name()
#define CHECK(cond) mtest::check((cond), #cond, __FILE__, __LINE__)
#define CHECK_NEAR(a, b, tol) mtest::check_near((a), (b), (tol), #a " ~ " #b, __FILE__, __LINE__)

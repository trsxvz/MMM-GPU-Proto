// A kernel of OpenACC or OpenMP accesses an illegal address, or reads wrong
// values, when an object stores a pointer to one of its own arrays and when this
// pointer is passed by reference to the function which computes the address. The
// results are right if the pointer is passed by value (-DBY_VALUE), and with
// -O0 and -O1.
#include <cstddef>
#include <cstdio>
#ifdef _OPENMP
#pragma omp declare target
#endif

#ifdef BY_VALUE
static constexpr double* at(double* const p, const std::size_t o) { return p + o; }
#else
static constexpr double* at(double* const& p, const std::size_t o) { return p + o; }
#endif

constexpr int N = 12;

struct Views {
  explicit constexpr Views(double* const p) : storage(p) {}
  constexpr double& operator[](const int i) const { return *at(this->storage, i); }
  double* storage;
};

struct Behaviour {
  double values[2 * N];
  Views x, y;
#pragma acc routine seq
  explicit constexpr Behaviour(const double a) : x(values), y(values + N) {
    for (int i = 0; i != N; ++i) {
      x[i] = a + i;
      y[i] = 0;
    }
  }
  constexpr double compute() {
    for (int i = 0; i != N; ++i) {
      for (int j = 0; j != N; ++j) {
        y[i] += x[j];
      }
    }
    double s = 0;
    for (int i = 0; i != N; ++i) {
      s += y[i];
    }
    return s;
  }
};

#ifdef _OPENMP
#pragma omp end declare target
#endif

int main() {
  constexpr int n = 1000;
  auto* const r = new double[n];
#ifdef _OPENMP
#pragma omp target teams distribute parallel for
#else
#pragma acc parallel loop
#endif
  for (int i = 0; i < n; ++i) {
    r[i] = Behaviour(i).compute();
  }
  int errors = 0;
  for (int i = 0; i != n; ++i) {
    errors += r[i] != N * (N * double(i) + (N * (N - 1)) / 2);
  }
  std::printf("%s: %d wrong values among %d\n", errors ? "FAILED" : "OK", errors, n);
  return errors != 0;
}

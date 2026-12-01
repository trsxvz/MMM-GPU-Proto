#ifndef MOCK_MFEMMGIS_CONFIG_HXX
#define MOCK_MFEMMGIS_CONFIG_HXX
#include <limits>
#include <string>
namespace mfem {
  template <typename T>
  class Array;
}
namespace mfem_mgis {
  using size_type = int;
#ifdef MOCK_FLOAT
  using real = float;
#else
  using real = double;
#endif
  struct Context;
}  // namespace mfem_mgis
#endif

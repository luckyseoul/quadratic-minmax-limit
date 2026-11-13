#ifndef QML_COHERENT_LIFT_INPUT_HPP
#define QML_COHERENT_LIFT_INPUT_HPP

#include <cstddef>
#include <cstdlib>
#include <stdexcept>
#include <vector>

namespace qml {
inline int lift_sign(const char *text) {
  char *end = nullptr;
  const long value = std::strtol(text, &end, 10);
  if (end == text || *end != '\0' || (value != -1 && value != 1))
    throw std::invalid_argument("dsign must be -1 or +1");
  return static_cast<int>(value);
}

// Host-only input path shared by the HIP scorer and its CPU regressions.
inline std::vector<float> lift_cross_block(const std::vector<float> &B,
                                          int m, int dsign) {
  if (m < 3 || m > 29 || m % 2 == 0 || B.size() != std::size_t(m) * m)
    throw std::invalid_argument("B must have odd order 3..29");
  if (dsign != -1 && dsign != 1)
    throw std::invalid_argument("dsign must be -1 or +1");
  std::vector<float> out(B.size());
  for (int i = 0; i < m; ++i)
    for (int j = 0; j < m; ++j) {
      const float v = B[std::size_t(i) * m + j];
      if ((i == j ? v != 0.f : (v != -1.f && v != 1.f)) ||
          v != B[std::size_t(j) * m + i])
        throw std::invalid_argument("B must be a symmetric zero-diagonal signing");
      out[i + std::size_t(j) * m] = v + (i == j ? float(dsign) : 0.f);
    }
  return out;
}
} // namespace qml
#endif

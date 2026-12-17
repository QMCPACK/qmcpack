#include <cmath>

#define DEFINE_VEC_UNARY(fn)                                                              \
  template<typename T>                                                                    \
  __attribute__((noinline)) void test_##fn(int n, const T* __restrict x, T* __restrict y) \
  {                                                                                       \
    for (int i = 0; i < n; ++i)                                                           \
      y[i] = std::fn(x[i]);                                                               \
  }

DEFINE_VEC_UNARY(sin)
DEFINE_VEC_UNARY(cos)
DEFINE_VEC_UNARY(exp)
DEFINE_VEC_UNARY(log)
DEFINE_VEC_UNARY(erf)
DEFINE_VEC_UNARY(erfc)
DEFINE_VEC_UNARY(asin)
DEFINE_VEC_UNARY(acos)
DEFINE_VEC_UNARY(atan)
DEFINE_VEC_UNARY(sinh)
DEFINE_VEC_UNARY(cosh)
DEFINE_VEC_UNARY(tanh)
DEFINE_VEC_UNARY(cbrt)

template<typename T>
__attribute__((noinline)) void test_pow(int n, const T* __restrict x, const T* __restrict p, T* __restrict y)
{
  for (int i = 0; i < n; ++i)
    y[i] = std::pow(x[i], p[i]);
}

template<typename T>
T run_tests(int n)
{
  T x[64], p[64], y[64];
  for (int i = 0; i < 64; ++i)
  {
    x[i] = T(0.01) * T(i + 1);
    p[i] = T(1.1) + T(0.01) * T(i + n);
  }
  T sum = T(0);
#define RUN_VEC_UNARY(fn) \
  test_##fn(n, x, y);     \
  sum += y[0];
  RUN_VEC_UNARY(sin)
  RUN_VEC_UNARY(cos)
  RUN_VEC_UNARY(exp)
  RUN_VEC_UNARY(log)
  RUN_VEC_UNARY(erf)
  RUN_VEC_UNARY(erfc)
  RUN_VEC_UNARY(asin)
  RUN_VEC_UNARY(acos)
  RUN_VEC_UNARY(atan)
  RUN_VEC_UNARY(sinh)
  RUN_VEC_UNARY(cosh)
  RUN_VEC_UNARY(tanh)
  RUN_VEC_UNARY(cbrt)
#undef RUN_VEC_UNARY
  test_pow(n, x, p, y);
  sum += y[0];
  return sum;
}

int main(int argc, char**)
{
  const int n = (argc & 63) + 1;
  return (run_tests<double>(n) + static_cast<double>(run_tests<float>(n))) > 1e9 ? 1 : 0;
}

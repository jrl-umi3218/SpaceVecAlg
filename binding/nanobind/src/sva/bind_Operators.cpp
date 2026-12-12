// filepath: binding/nanobind/src/sva/bind_operators_api.cpp
#include <SpaceVecAlg/Operators.h>
#include <SpaceVecAlg/SpaceVecAlg>

#include <nanobind/eigen/dense.h>
#include <nanobind/nanobind.h>
#include <nanobind/stl/bind_vector.h>
#include <new>
#include <vector>

namespace nb = nanobind;

namespace
{
template<typename T>
void bind_legacy_vector(nb::module_ & m, const char * name)
{
  auto binding = nb::bind_vector<std::vector<T>>(m, name);
  binding.def("__init__",
              [](std::vector<T> * self, nb::args args)
              {
                new(self) std::vector<T>();
                for(nb::handle arg : args)
                {
                  if(args.size() == 1 && (PySequence_Check(arg.ptr()) || PyIter_Check(arg.ptr())))
                  {
                    for(nb::handle item : nb::iter(arg))
                    {
                      self->push_back(nb::cast<T>(item));
                    }
                  }
                  else
                  {
                    self->push_back(nb::cast<T>(arg));
                  }
                }
              });
}
} // namespace

void bind_Operators(nb::module_ & m)
{
  using Mat3X = Eigen::Matrix<double, 3, Eigen::Dynamic>;

  m.def(
      "colwiseCrossEq",
      [](const Mat3X & m1, const Mat3X & m2, Mat3X & result)
      {
        // result is modified in-place, shape (3, N)
        sva::sva_internal::colwiseCrossEq(m1, m2, result);
      },
      nb::arg("m1"), nb::arg("m2"), nb::arg("result"),
      "Column-wise cross product: result[:,i] = m1[:,i] x m2[:,i] for each column");

  bind_legacy_vector<sva::ForceVecd>(m, "ForceVecdVector");
  bind_legacy_vector<sva::MotionVecd>(m, "MotionVecdVector");
  bind_legacy_vector<std::vector<sva::MotionVecd>>(m, "MotionVecdVectorVector");
  bind_legacy_vector<sva::PTransformd>(m, "PTransformdVector");
}

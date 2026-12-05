#include <Rcpp.h>

#include "core/build_info.hpp"

//' How the native core was compiled
//'
//' @return A list with the C++ standard and the compiler.
//' @keywords internal
// [[Rcpp::export(rng = false)]]
Rcpp::List core_build_info() {
    const openprimer::BuildInfo info = openprimer::build_info();
    return Rcpp::List::create(Rcpp::Named("cpp_standard") =
                                  static_cast<double>(info.cpp_standard),
                              Rcpp::Named("compiler") = info.compiler);
}

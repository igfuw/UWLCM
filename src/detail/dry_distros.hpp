/**
 * @file
 * @copyright University of Warsaw
 * @section LICENSE
 * GPLv3+ (see the COPYING file or http://www.gnu.org/licenses/)
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <tuple>
#include <vector>

#include <libcloudph++/lgrngn/opts_init.hpp>

namespace detail
{
  // aerosol distribution before the number of SDs representing it is known
  template<typename real_t>
  struct dry_distro_spec_t
  {
    real_t kappa, soluble_fraction;
    std::shared_ptr<libcloudphxx::common::unary_function<real_t>> n_of_lnrd; // n(ln(rd)) @ STP
  };

  // width of the ln(rd) range in which n(ln(rd)) exceeds a fixed fraction of its maximum
  // for a single lognormal mode the width is proportional to ln(stdev), independent of the fraction
  template<typename real_t>
  double lnrd_range(const libcloudphxx::common::unary_function<real_t> &n_of_lnrd)
  {
    const double lnrd_min = std::log(1e-14), lnrd_max = std::log(1e-3); // same search bounds as in libcloudph++
    const int n_pts = 10000;
    const double threshold = 1e-10; // relative to the maximum of n(ln(rd))

    std::vector<double> n(n_pts);
    const double dlnrd = (lnrd_max - lnrd_min) / (n_pts - 1);
    for (int i = 0; i < n_pts; ++i)
      n[i] = n_of_lnrd(real_t(lnrd_min + i * dlnrd));

    const double n_bound = *std::max_element(n.begin(), n.end()) * threshold;
    if (!(n_bound > 0))
      throw std::runtime_error("UWLCM: aerosol size distribution is zero everywhere");

    int first = 0, last = n_pts - 1;
    while (n[first] < n_bound) ++first;
    while (n[last] < n_bound) --last;
    return std::max(last - first, 1) * dlnrd;
  }

  // libcloudph++ dry_distros with the number of SDs specified per distribution;
  // a total sd_conc is split between distributions proportionally to their ln(rd) ranges,
  // like libcloudph++ did when sd_conc was common to all distributions
  template<typename real_t>
  libcloudphxx::lgrngn::dry_distros_t<real_t> make_dry_distros(
    const std::vector<dry_distro_spec_t<real_t>> &specs,
    const unsigned long long sd_conc,
    const unsigned long long sd_const_multi,
    const bool user_rd_range // rd_min and rd_max set by the user, i.e. the same ln(rd) range for all distributions
  )
  {
    if (sd_conc > 0 && sd_const_multi > 0)
      throw std::runtime_error("UWLCM: sd_conc and sd_const_multi cannot be used at the same time");

    std::vector<double> rng;
    double tot_rng = 0;
    for (auto const &spec : specs)
    {
      rng.push_back(sd_conc > 0 && !user_rd_range ? lnrd_range(*spec.n_of_lnrd) : 1.);
      tot_rng += rng.back();
    }

    libcloudphxx::lgrngn::dry_distros_t<real_t> dry_distros;
    for (std::size_t i = 0; i < specs.size(); ++i)
    {
      const unsigned long long n_sd = sd_conc > 0
        ? std::max<unsigned long long>(1, rng[i] / tot_rng * sd_conc + 0.5)
        : 0;
      dry_distros.emplace(
        std::make_tuple(specs[i].kappa, specs[i].soluble_fraction, n_sd, sd_const_multi),
        specs[i].n_of_lnrd
      );
    }
    return dry_distros;
  }
};

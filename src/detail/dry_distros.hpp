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

  // split sd_conc SDs into integer counts proportional to the weights, preserving the total
  // (largest remainder method), with at least one SD per distribution
  inline std::vector<unsigned long long> split_sd_conc(const std::vector<double> &weights, const unsigned long long sd_conc)
  {
    const std::size_t n = weights.size();
    if (sd_conc < n)
      throw std::runtime_error("UWLCM: sd_conc smaller than the number of aerosol distributions, each distribution needs at least one SD");

    double tot = 0;
    for (auto w : weights) tot += w;

    std::vector<unsigned long long> cnt(n);
    std::vector<double> rem(n);
    unsigned long long assigned = 0;
    for (std::size_t i = 0; i < n; ++i)
    {
      const double quota = weights[i] / tot * sd_conc;
      cnt[i] = quota;
      rem[i] = quota - cnt[i];
      assigned += cnt[i];
    }

    // hand out what is left after truncation to the largest remainders
    std::vector<std::size_t> order(n);
    for (std::size_t i = 0; i < n; ++i) order[i] = i;
    std::stable_sort(order.begin(), order.end(), [&rem](std::size_t a, std::size_t b) { return rem[a] > rem[b]; });
    for (std::size_t k = 0; assigned < sd_conc; ++k, ++assigned)
      ++cnt[order[k % n]];

    // each distribution gets at least one SD, taken from the one that has the most
    for (std::size_t i = 0; i < n; ++i)
      if (cnt[i] == 0)
      {
        --*std::max_element(cnt.begin(), cnt.end());
        cnt[i] = 1;
      }

    return cnt;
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
    if (sd_conc == 0 && sd_const_multi == 0)
      throw std::runtime_error("UWLCM: either sd_conc or sd_const_multi has to be positive");

    std::vector<unsigned long long> n_sd(specs.size(), 0);
    if (sd_conc > 0)
    {
      std::vector<double> rng;
      for (auto const &spec : specs)
        rng.push_back(user_rd_range ? 1. : lnrd_range(*spec.n_of_lnrd));
      n_sd = split_sd_conc(rng, sd_conc);
    }

    libcloudphxx::lgrngn::dry_distros_t<real_t> dry_distros;
    for (std::size_t i = 0; i < specs.size(); ++i)
      dry_distros.emplace(
        std::make_tuple(specs[i].kappa, specs[i].soluble_fraction, n_sd[i], sd_const_multi),
        specs[i].n_of_lnrd
      );
    return dry_distros;
  }
};

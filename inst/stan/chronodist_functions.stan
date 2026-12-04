/* Log-likelihood of one individual's recorded dates.

   The true event dates form a tree (root first in `order`). They are latent
   and summed out on a daily grid running from `depth * D` days before the
   earliest recorded date to the grid end `tc`. Each recorded date is either
   correct, with probability 1 - perror, or uniform over the `nerr` days a
   date could take. In real time (pmiss >= 0) a recorded event must have
   happened by the observation time `tobs` and is recorded with probability
   1 - pmiss; an unrecorded event is missing (pmiss) or has not happened yet.
   With pmiss < 0 unrecorded events are missing at random, as in chronofix.

   Leaves are handled in closed form. Inner nodes are convolved on the grid
   only where their belief is not constant, and an inner node with no recorded date in its subtree also gets the mass
   beyond the grid end in closed form.

   dates:   recorded dates relative to the earliest one, -100000 if missing
   pmf:     daily pmf of each delay over 0 to D - 1 days
   pgrowth: growth rate of the root event prior (used when growth == 1)
*/
real chronodist_dcdf(vector cdf, int x, int D) {
  if (x < 0) {
    return 0;
  }
  if (x >= D - 1) {
    return 1;
  }
  return cdf[x + 1];
}

real chronodist_dpmf(vector pmf, int x, int D) {
  if (x < 0 || x > D - 1) {
    return 0;
  }
  return pmf[x + 1];
}

real chronodist_root_lnorm(real r, int win) {
  if (win <= 1) {
    return 0;
  }
  if (abs(r) < 1e-8) {
    return log(win);
  }
  if (r > 0) {
    return log1m_exp(-r * win) - log1m_exp(-r);
  }
  return log(expm1(-r * win)) - log(expm1(-r));
}

real chronodist_ll(array[] int dates, int g, int tobs, int tref, int win,
                   array[] vector pmf, real perror, real pmiss,
                   real pgrowth, int growth,
                   array[,] int active, array[,] int parent,
                   array[,] int pdelay, array[,] int order,
                   array[] int depth, int D, real log_nerr) {
  int E = size(dates);
  int K = size(pmf);
  int real_time = pmiss >= 0;
  array[K] vector[D] cdf;
  for (k in 1:K) {
    cdf[k] = cumulative_sum(pmf[k]);
  }
  array[E] int obs;
  array[E] int sub_obs;
  array[E] int has_child = rep_array(0, E);
  int min_obs = 1000000000;
  int max_obs = -1000000000;
  for (e in 1:E) {
    obs[e] = active[g, e] == 1 && dates[e] != -100000;
    sub_obs[e] = obs[e];
    if (obs[e]) {
      min_obs = min(min_obs, dates[e]);
      max_obs = max(max_obs, dates[e]);
    }
  }
  int lo = min_obs - depth[g] * D;
  int hi = max_obs + depth[g] * D;
  int tc = real_time ? min(tobs, hi) : hi;
  int n = tc - lo + 1;
  for (i in 1:E) {
    int e = order[g, E - i + 1];
    if (e > 0 && parent[g, e] > 0) {
      sub_obs[parent[g, e]] = sub_obs[parent[g, e]] || sub_obs[e];
      has_child[parent[g, e]] = 1;
    }
  }
  real log_err = log(perror) - log_nerr;
  real p_err = exp(log_err);
  real log_ok = log_sum_exp(log1m(perror), log_err);
  real log_kept = real_time ? log1m(pmiss) : 0;
  real log_miss = real_time ? log(pmiss) : 0;
  int tlim = real_time ? tobs : 1000000000;
  // Every message, and so every node's incoming message, equals a baseline
  // except at the grid points flagged in `vary`. `base` holds the baseline
  // of each node's incoming message.
  array[E] vector[n] incoming;
  array[E] real base = rep_array(0.0, E);
  array[E, n] int vary = rep_array(0, E, n);
  for (e in 1:E) {
    incoming[e] = rep_vector(0, n);
  }
  for (i in 1:E) {
    int e = order[g, E - i + 1];
    if (e == 0 || parent[g, e] == 0) {
      continue;
    }
    int k = pdelay[g, e];
    int pe = parent[g, e];
    vector[n] msg;
    if (!has_child[e]) {
      // A leaf's message is constant except within a delay of its recorded
      // date or of the observation time, so only those points are computed.
      if (obs[e]) {
        msg = rep_vector(log_kept + log_err, n);
        base[pe] += log_kept + log_err;
        for (j in max(1, dates[e] - D + 2 - lo):min(n, dates[e] - lo + 1)) {
          int t = lo + j - 1;
          real fc = chronodist_dcdf(cdf[k], tlim - t, D);
          real fo = chronodist_dpmf(pmf[k], dates[e] - t, D);
          msg[j] = log_kept + log((1 - perror) * fo + p_err * fc + 1e-300);
          vary[pe, j] = 1;
        }
        if (real_time) {
          for (j in max(1, tlim - D + 3 - lo):n) {
            int t = lo + j - 1;
            real fc = chronodist_dcdf(cdf[k], tlim - t, D);
            real fo = chronodist_dpmf(pmf[k], dates[e] - t, D);
            msg[j] = log_kept + log((1 - perror) * fo + p_err * fc + 1e-300);
            vary[pe, j] = 1;
          }
        }
      } else if (real_time) {
        msg = rep_vector(log_miss, n);
        base[pe] += log_miss;
        for (j in max(1, tlim - D + 3 - lo):n) {
          real fc = chronodist_dcdf(cdf[k], tlim - lo - j + 1, D);
          msg[j] = log(pmiss * fc + 1 - fc + 1e-300);
          vary[pe, j] = 1;
        }
      } else {
        msg = rep_vector(0, n);
      }
    } else {
      // An inner node's belief equals its baseline away from the points
      // where its incoming message varies and from its recorded date. Its
      // message to the parent is then the baseline times the total delay
      // mass, except within a delay of those points or of the grid end, so
      // the convolution is only computed there.
      vector[n] bel = incoming[e];
      real bel_base = base[e];
      array[n] int bvary = vary[e];
      if (obs[e]) {
        bel += log_kept + log_err;
        bel_base += log_kept + log_err;
        if (dates[e] - lo + 1 <= n) {
          bel[dates[e] - lo + 1] += log_ok - log_err;
          bvary[dates[e] - lo + 1] = 1;
        }
      } else {
        bel += log_miss;
        bel_base += log_miss;
      }
      real m = max(bel);
      vector[n] b = exp(bel - m);
      real msg_base = bel_base + log(cdf[k][D]);
      msg = rep_vector(msg_base, n);
      base[pe] += msg_base;
      int next_vary = n + D;
      for (q in 1:n) {
        int j = n - q + 1;
        if (bvary[j]) {
          next_vary = j;
        }
        if (next_vary - j <= D - 1 || j >= n - D + 2) {
          // conv = sum_d pmf[d] * b[j + d] over the grid
          int len = min(D, n - j + 1);
          real conv = dot_product(pmf[k][1:len], b[j:(j + len - 1)]);
          if (!sub_obs[e]) {
            conv += exp(-m)
                    * (1 - chronodist_dcdf(cdf[k], tc - lo - j + 1, D));
          }
          msg[j] = log(conv + 1e-300) + m;
          vary[pe, j] = 1;
        }
      }
    }
    incoming[pe] += msg;
  }
  int r = order[g, 1];
  vector[n] bel = incoming[r];
  if (obs[r]) {
    bel += log_kept + log_err;
    if (dates[r] - lo + 1 <= n) {
      bel[dates[r] - lo + 1] += log_ok - log_err;
    }
  } else {
    bel += log_miss;
  }
  if (growth) {
    for (j in 1:n) {
      bel[j] += pgrowth * (lo + j - 1 - tref);
    }
    bel += -chronodist_root_lnorm(pgrowth, win);
  } else {
    bel += -log(win);
  }
  return log_sum_exp(bel);
}

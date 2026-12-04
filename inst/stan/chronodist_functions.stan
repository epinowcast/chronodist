/**
  * @defgroup chronodist Line list likelihood with errors and truncation
  *
  * One individual's recorded event dates are explained by true dates on a
  * tree of delays. A recorded date is correct with probability 1 - perror
  * and otherwise uniform over the `nerr` days a date can take. In real time
  * (pmiss >= 0) a recorded event must have happened by the observation time
  * and is recorded with probability 1 - pmiss; an unrecorded event is
  * missing or has not happened yet. With pmiss < 0 unrecorded events are
  * missing at random, as in chronofix.
  *
  * The true dates are summed out on a daily grid by passing messages from
  * the leaves of the tree to its root. Dates are relative to the earliest
  * recorded date and -100000 marks a missing one.
  */

/**
  * Daily delay distribution function
  *
  * @param cdf Cumulative delay pmf over 0 to D - 1 days.
  * @param x Delay in days.
  * @param D Maximum delay.
  * @return P(delay <= x).
  * @ingroup chronodist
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

/**
  * Daily delay probability mass
  *
  * @param pmf Delay pmf over 0 to D - 1 days.
  * @param x Delay in days.
  * @param D Maximum delay.
  * @return P(delay = x).
  * @ingroup chronodist
  */
real chronodist_dpmf(vector pmf, int x, int D) {
  if (x < 0 || x > D - 1) {
    return 0;
  }
  return pmf[x + 1];
}

/**
  * Log normalising constant of the exponential growth root prior
  *
  * @param r Daily growth rate.
  * @param win Number of days a root event can fall on.
  * @return log(sum_{k = 0}^{win - 1} exp(-r k)).
  * @ingroup chronodist
  */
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

/**
  * Which events of a pathway have a recorded date
  *
  * @param dates Recorded dates, -100000 if missing.
  * @param active Whether each event is in the individual's pathway.
  * @return 1 for each recorded event in the pathway, 0 otherwise.
  * @ingroup chronodist
  */
array[] int chronodist_recorded(array[] int dates, array[] int active) {
  int E = size(dates);
  array[E] int obs;
  for (e in 1:E) {
    obs[e] = active[e] == 1 && dates[e] != -100000;
  }
  return obs;
}

/**
  * The daily grid an individual's true dates are summed over
  *
  * Every true date reachable from a recorded one lies within `depth * D`
  * days of the recorded dates. In real time the grid stops at the
  * observation time.
  *
  * @param dates Recorded dates.
  * @param obs Output of chronodist_recorded().
  * @param depth Depth of the pathway's tree.
  * @param D Maximum delay.
  * @param tobs Observation time.
  * @param real_time Whether the observation time truncates the grid.
  * @return {first grid day, last grid day}.
  * @ingroup chronodist
  */
array[] int chronodist_grid(array[] int dates, array[] int obs, int depth,
                            int D, int tobs, int real_time) {
  int min_obs = 1000000000;
  int max_obs = -1000000000;
  for (e in 1:size(dates)) {
    if (obs[e]) {
      min_obs = min(min_obs, dates[e]);
      max_obs = max(max_obs, dates[e]);
    }
  }
  int hi = max_obs + depth * D;
  return {min_obs - depth * D, real_time ? min(tobs, hi) : hi};
}

/**
  * Which events have children and which have a recorded date below them
  *
  * @param obs Output of chronodist_recorded().
  * @param parent Parent event of each event, 0 for the root.
  * @param order Events in topological order, root first, padded with 0.
  * @return Two rows: whether each event has a child, and whether it or any
  *   event below it is recorded.
  * @ingroup chronodist
  */
array[,] int chronodist_subtrees(array[] int obs, array[] int parent,
                                 array[] int order) {
  int E = size(obs);
  array[2, E] int out;
  out[1] = rep_array(0, E);
  out[2] = obs;
  for (i in 1:E) {
    int e = order[E - i + 1];
    if (e > 0 && parent[e] > 0) {
      out[1, parent[e]] = 1;
      out[2, parent[e]] = out[2, parent[e]] || out[2, e];
    }
  }
  return out;
}

/**
  * Log evidence an event's record gives about its true date on the grid
  *
  * @param n Grid length.
  * @param lo First grid day.
  * @param date Recorded date.
  * @param obs Whether the date is recorded.
  * @param log_kept Log probability a happened event is recorded.
  * @param log_err Log probability of a given erroneous date.
  * @param log_ok Log probability of recording the true date.
  * @param log_miss Log probability a happened event is not recorded.
  * @return Log evidence for each grid day.
  * @ingroup chronodist
  */
vector chronodist_evidence(int n, int lo, int date, int obs, real log_kept,
                           real log_err, real log_ok, real log_miss) {
  if (!obs) {
    return rep_vector(log_miss, n);
  }
  vector[n] ev = rep_vector(log_kept + log_err, n);
  if (date - lo + 1 <= n) {
    ev[date - lo + 1] = log_kept + log_ok;
  }
  return ev;
}

/**
  * Log message from a recorded leaf on chosen grid days
  *
  * @param msg Message to fill in.
  * @param from,to Grid days to compute.
  * @param lo First grid day.
  * @param date Recorded date of the leaf.
  * @param pmf,cdf Delay pmf and its cumulative sum.
  * @param D Maximum delay.
  * @param tlim Observation time.
  * @param perror Error probability.
  * @param log_kept,log_err As in chronodist_evidence().
  * @return `msg` with days `from` to `to` filled in.
  * @ingroup chronodist
  */
vector chronodist_leaf_fill(vector msg, int from, int to, int lo, int date,
                            vector pmf, vector cdf, int D, int tlim,
                            real perror, real log_kept, real log_err) {
  vector[num_elements(msg)] out = msg;
  real p_err = exp(log_err);
  for (j in from:to) {
    int t = lo + j - 1;
    real fc = chronodist_dcdf(cdf, tlim - t, D);
    real fo = chronodist_dpmf(pmf, date - t, D);
    out[j] = log_kept + log((1 - perror) * fo + p_err * fc + 1e-300);
  }
  return out;
}

/**
  * Log message from a leaf event to its parent, in closed form
  *
  * The message is constant except within a delay of the leaf's recorded
  * date or of the observation time, so only those days are computed.
  *
  * @param n Grid length.
  * @param lo First grid day.
  * @param date Recorded date of the leaf.
  * @param obs Whether the leaf is recorded.
  * @param pmf,cdf Delay pmf and its cumulative sum.
  * @param D Maximum delay.
  * @param tlim Observation time (a large number outside real time).
  * @param perror,pmiss Error and missingness probabilities.
  * @param real_time Whether unrecorded events may not have happened.
  * @param log_kept,log_err As in chronodist_evidence().
  * @return Log message for each parent grid day.
  * @ingroup chronodist
  */
vector chronodist_leaf_msg(int n, int lo, int date, int obs, vector pmf,
                           vector cdf, int D, int tlim, real perror,
                           real pmiss, int real_time, real log_kept,
                           real log_err) {
  int near_t = max(1, tlim - D + 3 - lo);
  if (!obs) {
    if (!real_time) {
      return rep_vector(0, n);
    }
    vector[n] msg = rep_vector(log(pmiss), n);
    for (j in near_t:n) {
      real fc = chronodist_dcdf(cdf, tlim - lo - j + 1, D);
      msg[j] = log(pmiss * fc + 1 - fc + 1e-300);
    }
    return msg;
  }
  vector[n] msg = chronodist_leaf_fill(
    rep_vector(log_kept + log_err, n),
    max(1, date - D + 2 - lo), min(n, date - lo + 1), lo, date, pmf, cdf, D,
    tlim, perror, log_kept, log_err
  );
  if (real_time) {
    msg = chronodist_leaf_fill(
      msg, near_t, n, lo, date, pmf, cdf, D, tlim, perror, log_kept, log_err
    );
  }
  return msg;
}

/**
  * Convolve a belief over a child's date into its parent's date
  *
  * One dot product per day, as in EpiNow2's convolutions.
  *
  * @param b Belief over the child's date (natural scale).
  * @param pmf Delay pmf over 0 to D - 1 days.
  * @return For each parent day p, sum_d pmf[d] * b[p + d].
  * @ingroup chronodist
  */
vector chronodist_convolve(vector b, vector pmf) {
  int n = num_elements(b);
  int D = num_elements(pmf);
  vector[n] conv;
  for (j in 1:n) {
    int len = min(D, n - j + 1);
    conv[j] = dot_product(b[j:(j + len - 1)], pmf[1:len]);
  }
  return conv;
}

/**
  * Log message from an inner event to its parent
  *
  * An inner event with nothing recorded below it may also fall after the
  * grid, where it and its subtree are unrecorded with probability one; that
  * mass is added in closed form.
  *
  * @param bel Log belief over the event's date: its evidence plus the
  *   messages from its children.
  * @param pmf,cdf Delay pmf and its cumulative sum.
  * @param D Maximum delay.
  * @param sub_obs Whether anything at or below the event is recorded.
  * @return Log message for each parent grid day.
  * @ingroup chronodist
  */
vector chronodist_inner_msg(vector bel, vector pmf, vector cdf, int D,
                            int sub_obs) {
  int n = num_elements(bel);
  real m = max(bel);
  vector[n] conv = chronodist_convolve(exp(bel - m), pmf);
  if (!sub_obs) {
    for (j in 1:n) {
      conv[j] += exp(-m) * (1 - chronodist_dcdf(cdf, n - j, D));
    }
  }
  return log(conv + 1e-300) + m;
}

/**
  * Log prior on the root event's date over the grid
  *
  * @param n Grid length.
  * @param lo First grid day.
  * @param tref Observation time, the reference for growth.
  * @param win Number of days a root event can fall on.
  * @param pgrowth Daily growth rate.
  * @param growth Whether to use the growth prior rather than a flat one.
  * @return Log prior for each grid day.
  * @ingroup chronodist
  */
vector chronodist_root_prior(int n, int lo, int tref, int win, real pgrowth,
                             int growth) {
  if (!growth) {
    return rep_vector(-log(win), n);
  }
  vector[n] lp;
  for (j in 1:n) {
    lp[j] = pgrowth * (lo + j - 1 - tref);
  }
  return lp - chronodist_root_lnorm(pgrowth, win);
}

/**
  * Log-likelihood of one individual's recorded dates
  *
  * @param dates Recorded dates relative to the earliest, -100000 if missing.
  * @param g Pathway index.
  * @param tobs Observation time relative to the same anchor.
  * @param tref,win Growth reference time and root window.
  * @param pmf Daily pmf of each delay over 0 to D - 1 days.
  * @param perror Probability a recorded date is wrong.
  * @param pmiss Probability a happened event is unrecorded, or negative for
  *   missing at random.
  * @param pgrowth,growth Growth rate of the root prior, and whether to use
  *   it.
  * @param active,parent,pdelay,order,depth Pathway tree structure.
  * @param D Maximum delay.
  * @param log_nerr Log number of days an erroneous date can take.
  * @return The log-likelihood.
  * @ingroup chronodist
  */
real chronodist_ll(array[] int dates, int g, int tobs, int tref, int win,
                   array[] vector pmf, real perror, real pmiss,
                   real pgrowth, int growth,
                   array[,] int active, array[,] int parent,
                   array[,] int pdelay, array[,] int order,
                   array[] int depth, int D, real log_nerr) {
  int E = size(dates);
  int real_time = pmiss >= 0;
  int tlim = real_time ? tobs : 1000000000;
  array[E] int obs = chronodist_recorded(dates, active[g]);
  array[2] int bounds = chronodist_grid(
    dates, obs, depth[g], D, tobs, real_time
  );
  int lo = bounds[1];
  int n = bounds[2] - lo + 1;
  array[2, E] int sub = chronodist_subtrees(obs, parent[g], order[g]);
  real log_err = log(perror) - log_nerr;
  real log_ok = log_sum_exp(log1m(perror), log_err);
  real log_kept = real_time ? log1m(pmiss) : 0;
  real log_miss = real_time ? log(pmiss) : 0;
  array[E] vector[n] incoming;
  for (e in 1:E) {
    incoming[e] = rep_vector(0, n);
  }
  for (i in 1:E) {
    int e = order[g, E - i + 1];
    if (e == 0 || parent[g, e] == 0) {
      continue;
    }
    int k = pdelay[g, e];
    vector[D] cdf = cumulative_sum(pmf[k]);
    if (sub[1, e]) {
      vector[n] bel = incoming[e] + chronodist_evidence(
        n, lo, dates[e], obs[e], log_kept, log_err, log_ok, log_miss
      );
      incoming[parent[g, e]] += chronodist_inner_msg(
        bel, pmf[k], cdf, D, sub[2, e]
      );
    } else {
      incoming[parent[g, e]] += chronodist_leaf_msg(
        n, lo, dates[e], obs[e], pmf[k], cdf, D, tlim, perror, pmiss,
        real_time, log_kept, log_err
      );
    }
  }
  int r = order[g, 1];
  return log_sum_exp(
    incoming[r]
    + chronodist_evidence(
      n, lo, dates[r], obs[r], log_kept, log_err, log_ok, log_miss
    )
    + chronodist_root_prior(n, lo, tref, win, pgrowth, growth)
  );
}

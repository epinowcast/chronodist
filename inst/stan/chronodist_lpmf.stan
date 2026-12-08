/**
  * Daily pmf of one delay on one row
  *
  * This file is read into R by .cd_stan_lpmf(), which fills in its
  * placeholders for the model's delays, events and root prior, as epidist
  * does for its model chunks. Here they give one case per delay, calling
  * chronodist_delay_pmf() with the delay's primarycensored parameters. The
  * distributional parameters, one vector over rows each, are passed as
  * brms passes them, so they are not copied.
  *
  * @param k Delay.
  * @param i Row.
  * @param D Maximum delay.
  * @param primary_params Parameters of the primary distribution that are
  *   not distributional parameters.
  * @return The pmf over 0 to D - 1 days.
  * @ingroup chronodist
  */
vector chronodist_delay_pmf_k(int k, int i, cd_dpars_decl, data int D,
                              array[] real primary_params) {
cd_delay_pmf_cases
}

/**
  * One distributional parameter on one row
  *
  * Filled in by .cd_stan_lpmf() with one case per distributional parameter,
  * in the order brms passes them.
  *
  * @param j Distributional parameter.
  * @param i Row.
  * @return Its value on the row.
  * @ingroup chronodist
  */
real chronodist_dpar(int j, int i, cd_dpars_decl) {
cd_dpar_cases
}

/**
  * A probability of each event on one row
  *
  * The shared probability, moved for each event by its offset on the logit
  * scale. An offset fixed at 0 has index 0 and is not read, so events
  * without one take the shared probability as it is.
  *
  * @param j Distributional parameter of the shared probability.
  * @param off Distributional parameter of each event's offset, 0 if fixed
  *   at 0.
  * @param i Row.
  * @return The probability of each event on the row.
  * @ingroup chronodist
  */
vector chronodist_event_prob(int j, data array[] int off, int i,
                             cd_dpars_decl) {
  int E = size(off);
  real p = chronodist_dpar(j, i, cd_dpars_pack);
  vector[E] out = rep_vector(p, E);
  for (e in 1:E) {
    if (off[e] > 0) {
      out[e] = inv_logit(logit(p) + chronodist_dpar(off[e], i, cd_dpars_pack));
    }
  }
  return out;
}

/**
  * Log-likelihood of a slice of rows
  *
  * The body of chronodist_lpmf(). Rows are sorted by stratum, and every
  * parameter is shared within a stratum, so each delay pmf, pair of delays,
  * table and normaliser is built once per stratum, and again only when it
  * changes. Pathways the closed form covers use chronodist_closed_ll() and
  * the others chronodist_ll().
  *
  * The distributional parameters, one vector over rows each, come first,
  * as brms passes them. They are read with chronodist_dpar() and
  * chronodist_delay_pmf_k() rather than packed into one array, which would
  * copy every one of them on each call.
  *
  * @param dates Recorded date of each event by row, relative to the row's
  *   earliest.
  * @param g,tobs,tref,win Pathway, observation time, and first day and
  *   number of days of the root window, by row.
  * @param ewin Number of days from `tref` a wrong date can fall on, by row.
  *   It is `win` unless the row is not censored.
  * @param stratum,w Stratum and number of individuals of each row.
  * @param active,parent,pdelay,order,depth Pathway tree structure.
  * @param reach Latest an event can fall after the root, by pathway, as in
  *   chronodist_ll().
  * @param srange,spaths,spmf First and last row, pathways used and pmf of
  *   each delay, by stratum. The third column of `srange` is the stratum's
  *   root curve, a column of `lqs`.
  * @param D Largest maximum delay, the length of every pmf.
  * @param Dk Maximum delay of each delay. Each pmf is zero from it on.
  * @param NF Number of pathway and recorded pattern combinations.
  * @param entry Entry event, 0 for the root.
  * @param pairs,pair,closed Pairs of delays in sequence, the pair of each
  *   event with a leaf below it, and whether the closed form covers each
  *   pathway.
  * @param lags,tails,lagid,tailid Closed-form tables and their indices.
  * @param cfcol,root,basis,term_offset,far,late Row indices built in R,
  *   for each component of a possible pathway.
  * @param crow Each component's pathway, whether it is a possible pathway
  *   of its individual, its position in the index arrays (0 if not
  *   possible), and its far and late keys, as for far and late rows below.
  *   A component is one pathway of an individual, with the row whose
  *   parameters it takes.
  * @param cmp For each row, its first component and number of components,
  *   then for the row an individual is counted on, the first position of
  *   its components in unit and their number.
  * @param unit The components of each individual in turn. Without the
  *   pathway probabilities an individual is one component. With them it
  *   has one for every pathway: its possible pathways give its likelihood,
  *   weighted by their probabilities, and every pathway normalises it.
  * @param ppath_dp Index of each `ppath` parameter among the distributional
  *   parameters, for the pathways after the first.
  * @param mpat Pattern of each row, built in R: its number, 0 for none, and
  *   the first and last position of its messages in the stratum's store.
  *   Rows of a pattern share their messages below the root, so they are
  *   built once per stratum (chronodist_closed_msgs() and
  *   chronodist_grid_msgs()).
  * @param kids,below Children of the root and the leaf below each.
  * @param start First row of the slice.
  * @param primary_params As in chronodist_delay_pmf_k().
  * @param lqs Log root curves over the root window, one column per curve,
  *   or a 1 by 1 matrix of 0 without a root curve.
  * @param root_prior The root prior, as in the group description.
  * @param perror_dp,pmiss_dp,pgrowth_dp Index of `perror`, `pmiss` and
  *   `pgrowth` among the distributional parameters, 0 without growth.
  * @param perror_off,pmiss_off Index of each event's offset to `perror`
  *   and `pmiss`, as in chronodist_event_prob().
  * @param error_kind The error families, 1 for uniform, 2 for Laplace and
  *   3 for normal.
  * @param error_size_dp,error_theta_dp Index of each family's kernel
  *   parameter and mixing weight among the distributional parameters, 0
  *   for none.
  * @param error_reach Largest shift of an error kernel, 0 without one.
  * @return The log-likelihood of the slice.
  * @ingroup chronodist
  */
real chronodist_lpmf_impl(cd_dpars_decl, array[,] int dates,
                          array[] int g, array[] int tobs,
                          array[] int tref, array[] int win,
                          array[] int ewin,
                          array[] int stratum, data array[] real w,
                          array[,] int active, array[,] int parent,
                          array[,] int pdelay, array[,] int order,
                          array[] int depth, array[] int reach,
                          data array[,] int srange,
                          data array[,] int spaths, data array[,] int spmf,
                          data int D, data array[] int Dk, data int NF,
                          data int entry,
                          data array[,] int pairs, data array[,] int pair,
                          data array[] int closed, data array[,] int lags,
                          data array[,] int tails, data array[,] int lagid,
                          data array[,] int tailid, data array[,] int cfcol,
                          data array[,] int root, data array[,,] int basis,
                          data array[,,] int term_offset,
                          data array[,] int crow,
                          data array[,] int mpat,
                          data array[,] int kids, data array[,] int below,
                          data array[,] int cmp, data array[] int unit,
                          data array[] int ppath_dp,
                          int start, array[] real primary_params, matrix lqs,
                          data int root_prior, data int perror_dp,
                          data int pmiss_dp, data array[] int perror_off,
                          data array[] int pmiss_off, data int pgrowth_dp,
                          data array[] int error_kind,
                          data array[] int error_size_dp,
                          data array[] int error_theta_dp,
                          data int error_reach) {
  int N = size(g);
  int last = start + N - 1;
  int G = size(depth);
  int E = dims(active)[2];
  int K = dims(spmf)[2];
  int P = size(pairs);
  int NT = size(lags) + size(tails) + 1;
  // Delays a slice never uses stay at zero.
  array[K] vector[D] pmf = rep_array(rep_vector(0, D), K);
  array[K] vector[D] cdf = pmf;
  array[P] vector[2 * D - 1] conv = rep_array(rep_vector(0, 2 * D - 1), P);
  array[P] vector[2 * D - 1] cconv = conv;
  array[NT] vector[max(4 * D - 3, 2 * K + 2 * P)] tab;
  // The pmf each delay holds, and the step at which each delay, pair and
  // table was last built, so each is built again only when it changes.
  array[K] int held = rep_array(0, K);
  array[K] int kstep = rep_array(0, K);
  array[P] int pstep = rep_array(0, P);
  array[NT - 1] int tstep = rep_array(0, NT - 1);
  int step = 0;
  array[G] real lnorm;
  array[E] int di;
  vector[E] pe;
  vector[E] pm;
  matrix[4, 3 * E] cf;
  // The error families: the uniform family's mixing weight, and the
  // weights of each kernel's shifts and its mixing weight.
  int NE = size(error_kind);
  int NK = 0;
  for (c in 1:NE) {
    NK += error_kind[c] > 1;
  }
  real pu;
  matrix[error_reach, NK] kwt;
  vector[NK] kth;
  // The stratum's kernel, and each delay's and pair's pmf smoothed by it,
  // for records the window and the observation time do not cut.
  vector[NK > 0 ? 2 * error_reach + 1 : 0] k0;
  array[K] vector[NK > 0 ? D + 2 * error_reach : 0] sk;
  array[P] vector[NK > 0 ? 2 * D - 1 + 2 * error_reach : 0] sk2;
  vector[0] nok0;
  array[E] vector[0] noks;
  real rho;
  real lwin;
  real tgt = 0;
  // The likelihood of roots after every recorded date, by pathway and
  // recorded pattern and by the number of days before the observation
  // time, and the step it was built at.
  array[NF] vector[max(reach)] ftail;
  array[NF] int fstep = rep_array(0, NF);
  // The terms of each child's message that pin no recorded date, by
  // pathway and recorded pattern, which near rows look up and the
  // likelihood of roots after every recorded date is built from.
  array[NF, E] vector[2 * D - 2] kfree;
  array[NF] int kfstep = rep_array(0, NF);
  array[0] vector[2 * D - 2] none;
  // The root message of grid rows whose every record is wrong, by pathway
  // and recorded pattern, and the step it was built at.
  array[NF] vector[max(reach) + 1] gtail;
  array[NF] int gstep = rep_array(0, NF);
  vector[0] nomsgs;
  // The root curve of the stratum being summed, its weights and their
  // running sums for the closed form, set again only when the curve
  // changes from one stratum to the next.
  int held_curve = 0;
  vector[rows(lqs)] lq;
  vector[rows(lqs)] wq;
  vector[rows(lqs) + 1] cw;
  // Each component's likelihood and its pathway's normalising constant, for
  // the components of the slice's rows.
  int u0 = cmp[start, 1];
  int nu = cmp[last, 1] + cmp[last, 2] - u0;
  vector[nu] lpc = rep_vector(0, nu);
  vector[nu] lnc = rep_vector(0, nu);
  // Rows are sorted by stratum, so each stratum's rows in this slice are a
  // block, and the slice holds only strata from its first row's to its
  // largest.
  for (s in stratum[1]:max(stratum)) {
    // Ternaries rather than max() and min(), which do not compile for the
    // slice bounds `reduce_sum` passes.
    int r = (srange[s, 1] > start ? srange[s, 1] : start) - start + 1;
    int r_hi = (srange[s, 2] < last ? srange[s, 2] : last) - start + 1;
    if (r > r_hi) {
      continue;
    }
    step += 1;
    int sc = root_prior == 2 ? srange[s, 3] : 1;
    if (sc != held_curve) {
      lq = col(lqs, sc);
      wq = exp(lq);
      cw = append_row(0, cumulative_sum(wq));
      held_curve = sc;
    }
    // The pathways of the stratum's components.
    array[G] int gused = spaths[s];
    array[K] int used = chronodist_paths_delays(gused, active, pdelay, K);
    // Every parameter is shared within a stratum, so so is everything built
    // from them.
    pe = chronodist_event_prob(perror_dp, perror_off, r, cd_dpars_pack);
    pm = chronodist_event_prob(pmiss_dp, pmiss_off, r, cd_dpars_pack);
    if (root_prior == 1) {
      rho = chronodist_dpar(pgrowth_dp, r, cd_dpars_pack);
      lwin = chronodist_root_lnorm(rho, win[r]);
    } else {
      rho = 0;
      lwin = log(win[r]);
    }
    // A wrong date is uniform over the row's root window, or near the true
    // date, with mixing weights from a softmax with the first family as
    // reference.
    {
      vector[NE] eta;
      for (c in 1:NE) {
        eta[c] = error_theta_dp[c] > 0
                   ? chronodist_dpar(error_theta_dp[c], r, cd_dpars_pack)
                   : 0;
      }
      vector[NE] th = softmax(eta);
      int m = 0;
      pu = 0;
      for (c in 1:NE) {
        if (error_kind[c] == 1) {
          pu += th[c];
        } else {
          m += 1;
          kth[m] = th[c];
          kwt[:, m] = chronodist_error_w(
            error_kind[c],
            chronodist_dpar(error_size_dp[c], r, cd_dpars_pack), error_reach
          );
        }
      }
    }
    cf = chronodist_cf_kinds(pe, pu, pm, ewin[r], entry);
    // A root more than a kernel's reach after every record makes each record
    // a uniform error.
    int kws = pu < 1 ? error_reach : 0;
    profile("cd_pmf") {
      for (k in 1:K) {
        if (used[k] && spmf[s, k] != held[k]) {
          // Each delay is truncated at its own maximum.
          pmf[k][1:Dk[k]] = chronodist_delay_pmf_k(
            k, r, cd_dpars_pack, Dk[k], primary_params
          );
          cdf[k] = cumulative_sum(pmf[k]);
          held[k] = spmf[s, k];
          kstep[k] = step;
        }
      }
    }
    profile("cd_pairs") {
      for (p in 1:P) {
        int k1 = pairs[p, 1];
        int k2 = pairs[p, 2];
        if (used[k1] && used[k2]
            && pstep[p] < max(kstep[k1], kstep[k2])) {
          // Each delay is convolved only up to its own maximum.
          array[2] vector[2 * D - 1] pc = chronodist_pair_pmf(
            pmf[k1][1:Dk[k1]], pmf[k2][1:Dk[k2]], 2 * D - 1
          );
          conv[p] = pc[1];
          cconv[p] = pc[2];
          pstep[p] = step;
        }
      }
    }
    // Only a window of 4 kws + 1 days or more leaves a record's kernel uncut.
    int wide = 0;
    for (i in r:r_hi) {
      wide = wide || ewin[i] > 4 * kws;
    }
    if (kws > 0 && wide) {
      profile("cd_kernel") {
        k0 = chronodist_kernel_k0(kwt, kth);
        for (k in 1:K) {
          if (used[k]) {
            sk[k] = chronodist_smooth(k0, pmf[k]);
          }
        }
        for (p in 1:P) {
          if (used[pairs[p, 1]] && used[pairs[p, 2]]) {
            sk2[p] = chronodist_smooth(k0, conv[p]);
          }
        }
      }
    }
    // A root curve sums over the root's days without the tables.
    if (root_prior != 2) {
      profile("cd_tables") {
        array[NT - 1] int todo = chronodist_tables_todo(
          lags, tails, used, pairs, kstep, tstep
        );
        tab = chronodist_tables(
          tab, todo, pmf, cdf, conv, cconv, lags, tails, rho, D, Dk, used,
          pairs
        );
        for (l in 1:(NT - 1)) {
          if (todo[l]) {
            tstep[l] = step;
          }
        }
      }
    }
    lnorm = rep_array(0, G);
    profile("cd_lnorm") {
      for (h in 1:G) {
        if (!gused[h]) {
          continue;
        }
        if (tobs[r] >= chronodist_inf_time()) {
          lnorm[h] = chronodist_inf_lnorm(pm, active[h]);
        } else {
          lnorm[h] = chronodist_cond_lnorm(
            pmf, parent[h], pdelay[h], order[h], entry, reach[h], win[r],
            rho, root_prior, lq, pm, D
          );
        }
      }
    }
    // Each pattern's messages are stored once for the stratum, from the
    // positions built in R.
    int m_lo = 0;
    int m_hi = 0;
    int p_lo = 0;
    int p_hi = 0;
    for (i in r:r_hi) {
      int ri = start + i - 1;
      for (u in cmp[ri, 1]:(cmp[ri, 1] + cmp[ri, 2] - 1)) {
        int ci = crow[u, 3];
        if (ci > 0 && mpat[ci, 1] > 0) {
          if (p_lo == 0) {
            m_lo = mpat[ci, 2];
            m_hi = mpat[ci, 3];
            p_lo = mpat[ci, 1];
            p_hi = p_lo;
          }
          m_lo = min(m_lo, mpat[ci, 2]);
          m_hi = max(m_hi, mpat[ci, 3]);
          p_lo = min(p_lo, mpat[ci, 1]);
          p_hi = max(p_hi, mpat[ci, 1]);
        }
      }
    }
    vector[m_hi - m_lo] mstore;
    array[p_hi - p_lo + 1] int mbuilt = rep_array(0, p_hi - p_lo + 1);
    profile("cd_rows") {
      for (i in r:r_hi) {
        int ri = start + i - 1;
        // Rows without components, such as the days of the root window a
        // smooth curve is built on, add nothing.
        if (cmp[ri, 2] == 0) {
          continue;
        }
        // Filled element by element: whole-array assignments allocate and
        // check sizes once per row.
        for (e in 1:E) {
          di[e] = dates[e, i];
        }
        // One message pass per possible pathway on this row.
        for (u in cmp[ri, 1]:(cmp[ri, 1] + cmp[ri, 2] - 1)) {
          int gc = crow[u, 1];
          int ci = crow[u, 3];
          lnc[u - u0 + 1] = lnorm[gc];
          if (!crow[u, 2]) {
            continue;
          }
          real lp;
          if (closed[gc]) {
            // A far row sums its early roots with no observation time. A near
            // row sums its roots up to its latest record. Both look up the
            // later roots, which make every record wrong.
            int fk = crow[u, 4];
            int lk = crow[u, 5];
            int t_ev = fk > 0 ? chronodist_inf_time() : tobs[i];
            int tcut = tobs[i];
            if (fk > 0) {
              tcut -= reach[gc];
            } else if (lk > 0) {
              tcut = min(root[ci, 2] + kws, tobs[i]);
            }
            int nk = 0;
            while (nk < E && kids[gc, nk + 1] > 0) {
              nk += 1;
            }
            if (lk > 0 && kfstep[lk] != step) {
              for (j in 1:nk) {
                int e = kids[gc, j];
                kfree[lk, j] = chronodist_kid_free(
                  e, below[gc, e], gc, pair, pdelay, cfcol, ci, cf, cdf,
                  cconv, D
                );
              }
              kfstep[lk] = step;
            }
            real tail = 0;
            if (lk > 0 && tobs[i] > tcut) {
              if (fstep[lk] != step) {
                ftail[lk][1:reach[gc]] = chronodist_late_tail_closed(
                  kfree[lk, 1:nk], cf[2, cfcol[ci, order[gc, 1]]],
                  reach[gc], win[i], rho, root_prior, lq, D
                );
                fstep[lk] = step;
              }
              tail = ftail[lk][tobs[i] - tcut];
            }
            int cached = fk == 0 && lk > 0;
            int mp = mpat[ci, 1];
            int moff = mpat[ci, 2] - m_lo;
            if (mp > 0 && !mbuilt[mp - p_lo + 1]
                && chronodist_closed_window(
                  tref[i], win[i], tcut, root[ci, 1], root[ci, 2], reach[gc],
                  depth[gc], nk, root_prior, kws
                )) {
              array[2] int ks = chronodist_kid_span(
                di, cfcol, ci, order[gc, 1]
              );
              array[2, 2] int iv = chronodist_msg_runs(
                ks[1], ks[2], t_ev, reach[gc], fk == 0, tcut
              );
              int sz = chronodist_msgs_size(iv, root_prior);
              if (sz > mpat[ci, 3] - mpat[ci, 2]) {
                reject("chronodist: too little room for a row's messages.");
              }
              profile("cd_msgs") {
                mstore[(moff + 1):(moff + sz)] = chronodist_closed_msgs(
                  iv, gc, kids, below, pair, pdelay, di, cfcol, ci, cf, pmf,
                  cdf, conv, cconv, D, t_ev, cached ? kfree[lk] : none, rho,
                  root_prior, noks, noks, 0
                );
              }
              mbuilt[mp - p_lo + 1] = 1;
            }
            lp = chronodist_closed_ll(
              di, gc, t_ev, tcut, tref[i], win[i], ewin[i], cfcol, root,
              basis,
              term_offset, ci, cf, pmf, cdf, conv, cconv, tab, rho, root_prior,
              lwin, lq, wq, cw, fk == 0, order, depth, reach, kids, below,
              pair,
              pdelay, lagid, tailid, tail, cached ? kfree[lk] : none, kwt, kth,
              kws > 0 && wide ? k0 : nok0, sk, sk2, D,
              mp > 0 ? mstore : nomsgs, moff
            );
          } else {
            int mp = mpat[ci, 1];
            int moff = mpat[ci, 2] - m_lo;
            if (mp > 0 && !mbuilt[mp - p_lo + 1]) {
              int sz = chronodist_grid_size(
                di, gc, tobs[i], active, order, depth, reach, 0
              );
              if (sz > mpat[ci, 3] - mpat[ci, 2]) {
                reject("chronodist: too little room for a row's messages.");
              }
              profile("cd_msgs") {
                mstore[(moff + 1):(moff + sz)] = chronodist_grid_msgs(
                  di, gc, tobs[i], pmf, cdf, pe, pu, kwt, kth, pm, active,
                  parent, pdelay, order, depth, reach, D, entry, tref[i],
                  ewin[i]
                );
              }
              mbuilt[mp - p_lo + 1] = 1;
            }
            // The root message when every record is wrong depends only on
            // the recorded pattern.
            int lk = crow[u, 5];
            int L = reach[gc] + 1;
            if (lk > 0 && gstep[lk] != step) {
              gtail[lk][1:L] = chronodist_grid_tail(
                di, gc, pmf, pe, pu, pm, ewin[i], active, parent, pdelay,
                order, L, D, entry
              );
              gstep[lk] = step;
            }
            lp = chronodist_grid_ll(
              di, gc, tobs[i], tref[i], win[i], ewin[i], pmf, cdf, pe, pu,
              kwt, kth,
              pm, rho,
              root_prior, lq, cw, active, parent, pdelay, order, depth, reach, D,
              entry, mp > 0 ? mstore : nomsgs, moff,
              lk > 0 ? gtail[lk][1:L] : nomsgs
            );
          }
          lpc[u - u0 + 1] = lp;
        }
      }
    }
  }
  // Each individual is its possible pathways' likelihoods weighted by
  // their probabilities, normalised by the probability of being in the
  // line list averaged over every pathway. Without pathway probabilities
  // it is its own pathway's likelihood over its normalising constant.
  for (i in 1:N) {
    int ri = start + i - 1;
    int n_u = cmp[ri, 4];
    if (n_u == 0) {
      continue;
    }
    if (!cd_mix_id) {
      int u = unit[cmp[ri, 3]] - u0 + 1;
      tgt += w[i] * (lpc[u] - lnc[u]);
      continue;
    }
    vector[G] eta = rep_vector(0, G);
    for (h in 2:G) {
      eta[h] = chronodist_dpar(ppath_dp[h - 1], i, cd_dpars_pack);
    }
    vector[G] lpp = log_softmax(eta);
    vector[n_u] num = rep_vector(negative_infinity(), n_u);
    vector[n_u] den;
    for (j in 1:n_u) {
      int u = unit[cmp[ri, 3] + j - 1];
      int gc = crow[u, 1];
      den[j] = lpp[gc] + lnc[u - u0 + 1];
      if (crow[u, 2]) {
        num[j] = lpp[gc] + lpc[u - u0 + 1];
      }
    }
    tgt += w[i] * (log_sum_exp(num) - log_sum_exp(den));
  }
  return tgt;
}

/**
  * Log-likelihood of a slice of rows, as brms calls it
  *
  * Packs the recorded dates brms passes, one argument per event, and calls
  * chronodist_lpmf_impl().
  *
  * @param y Number of recorded dates of each row.
  * @param strata Each stratum's `srange`, `spaths` and `spmf` of
  *   chronodist_lpmf_impl() side by side.
  * @param crow Each row's `far` and `late` keys.
  * @param kb Each pathway's `kids`, then its `below`.
  * @return The log-likelihood of the slice.
  * @ingroup chronodist
  */
real chronodist_lpmf(array[] int y, cd_dpars_decl,
                     array[] int g, array[] int tobs, array[] int tref,
                     array[] int win, array[] int ewin, cd_dates_decl,
                     array[] int stratum, data array[] real w,
                     array[,] int active, array[,] int parent,
                     array[,] int pdelay, array[,] int order,
                     array[] int depth, array[] int reach,
                     data array[,] int strata,
                     data int D, data array[] int Dk, data int NF,
                     data int entry,
                     data array[,] int pairs, data array[,] int pair,
                     data array[] int closed, data array[,] int lags,
                     data array[,] int tails, data array[,] int lagid,
                     data array[,] int tailid, data array[,] int cfcol,
                     data array[,] int root, data array[,,] int basis,
                     data array[,,] int term_offset,
                     data array[,] int crow, data array[,] int mpat,
                     data array[,,] int kb, data array[,] int cmp,
                     data array[] int unit,
                     int start,
                     array[] real primary_paramscd_lq_decl) {
  return chronodist_lpmf_impl(
    cd_dpars_pack, {cd_dates_pack}, g, tobs, tref, win, ewin, stratum, w,
    active, parent, pdelay, order, depth, reach, strata[:, 1:3],
    strata[:, 4:(3 + size(depth))],
    strata[:, (4 + size(depth)):(3 + size(depth) + size(Dk))], D,
    Dk, NF,
    entry, pairs, pair, closed, lags, tails, lagid, tailid, cfcol, root,
    basis, term_offset, crow, mpat, kb[:, 1], kb[:, 2], cmp, unit,
    cd_ppath_dp,
    start,
    primary_params,
    cd_lq_pass, cd_root_prior_id, cd_perror_dp, cd_pmiss_dp,
    {cd_perror_off}, {cd_pmiss_off}, cd_pgrowth_dp, {cd_error_kind},
    {cd_error_size_dp}, {cd_error_theta_dp}, cd_error_reach
  );
}

import numpy as np
from param_calibration import SimulationProtocol
from pydream_util import *
from operator import truediv
from pandas.api.types import is_list_like


class ConservationWarmStart:
    """
    Deterministic conservation-preserving initialization for a verified model.

    C, target_map, reference and anchors must be in the solver's species and parameter order. Model-specific
    verification belongs in setup, not the MCMC loop.
    """
    def __init__(self, C, target_map, reference, anchors):
        self.C = np.array(C, dtype=float, copy=True)
        self.target_map = np.array(target_map, dtype=float, copy=True)
        self.reference = np.array(reference, dtype=float, copy=True)
        self.anchors = np.array(anchors, dtype=int, copy=True)
        if self.C.ndim != 2 or not all(self.C.shape):
            raise ValueError('C must be a nonempty matrix.')
        n_pools, n_species = self.C.shape
        if (self.target_map.ndim != 2 or self.target_map.shape[0] != n_pools or
                self.reference.shape != (n_species,) or self.anchors.shape != (n_pools,) or
                np.any(self.anchors < 0) or np.any(self.anchors >= n_species) or
                not np.array_equal(self.C[:, self.anchors], np.eye(n_pools))):
            raise ValueError('Invalid matrix, reference or anchor dimensions.')
        for a in (self.C, self.target_map, self.reference):
            if not np.isfinite(a).all() or np.any(a < 0):
                raise ValueError('Matrices and reference must be finite and nonnegative.')
        self.totals = self.C @ self.reference
        self.mask = self.C > 0
        self.unconserved = ~np.any(self.mask, axis=0)


    @classmethod
    def from_file(cls, solver, reference_file, no_sample):
        """Load and verify an audited reference for a PySB model.

        The NPZ archive must contain the audited species order, stoichiometry, reference, conservation matrix, anchors,
        nominal initial species vector, and sampled parameter names and nominal values. Initial amounts must be
        specified by model Parameters, not Expressions.
        """
        model = solver.model
        with np.load(reference_file, allow_pickle=False) as data:
            C = data['C']
            S = data['S']
            reference = data['reference']
            anchors = data['anchors']
            species = data['species'].tolist()
            sampled_names = data['sampled_names'].tolist()
            sampled_nominal = data['sampled_nominal']
            nominal_initials = data['nominal_initials']

        params = list(model.parameters)
        names = [p.name for p in params]
        base = np.array([p.value for p in params], dtype=float)
        sampled = [i for i, name in enumerate(names) if name not in no_sample]
        if ([names[i] for i in sampled] != sampled_names or
                not np.array_equal(base[sampled], sampled_nominal)):
            raise ValueError('Sampled parameters differ from the audited model.')

        # Generate/verify the network and map initial amounts to species.
        out = solver.run(tspan=np.array([0., 1.]), param_values=base.copy())
        if [str(sp) for sp in model.species] != species:
            raise ValueError('Species ordering differs from the audited model.')
        current_S = np.zeros((len(species), len(model.reactions)), dtype=int)
        for j, reaction in enumerate(model.reactions):
            for i in reaction['reactants']:
                current_S[int(i), j] -= 1
            for i in reaction['products']:
                current_S[int(i), j] += 1
        if not np.array_equal(current_S, S) or np.any(C @ current_S):
            raise ValueError('Reaction stoichiometry differs from the audited model.')

        I = np.zeros((len(species), len(params)), dtype=int)
        for initial in model.initials:
            I[model.get_species_index(initial.pattern), names.index(initial.value.name)] += 1
        if (not np.allclose(I @ base, out.species[0], rtol=1e-12, atol=1e-12) or
                not np.allclose(I @ base, nominal_initials, rtol=1e-12, atol=1e-12)):
            raise ValueError('Initial amount mapping differs from the audited model.')
        if not np.allclose(C @ reference, C @ I @ base, rtol=1e-10, atol=1e-10):
            raise ValueError('Nominal reference does not satisfy conservation.')

        return cls(C, C @ I, reference, anchors)


    def __call__(self, param_values):
        pv = np.asarray(param_values, dtype=float)
        if pv.shape != (self.target_map.shape[1],) or not np.isfinite(pv).all():
            raise ValueError('Expected a finite full parameter vector.')
        target = self.target_map @ pv
        if not np.isfinite(target).all() or np.any(target < 0):
            raise ValueError('Invalid conserved pool targets.')
        ratios = np.divide(target, self.totals, out=np.ones_like(target), where=self.totals > 0)
        ratios[target == 0] = 0.
        factors = np.min(np.where(self.mask, ratios[:, None], np.inf), axis=0)
        factors[self.unconserved] = 1.
        x = self.reference * factors
        residual = target - self.C @ x
        if np.any(residual < -1e-10 * np.maximum(target, 1.)):
            raise RuntimeError('Scaling exceeded a pool target.')
        x[self.anchors] += np.maximum(residual, 0.)
        if (not np.isfinite(x).all() or np.any(x < 0) or
                not np.allclose(self.C @ x, target, rtol=1e-10, atol=1e-10)):
            raise RuntimeError('Warm start failed conservation/nonnegativity check.')
        return x


def validate_time_perturb_value(time_perturb_value):
    """
    Validates and **modifies in place** the given dictionary to ensure it follows the expected format:
    {time: [(perturb_name, value), ...]} or {time: (perturb_name, value)}

    - Keys must be numeric (int or float).
    - Values must be either:
      - A single list-like object of exactly 2 elements
      - A list-like object of list-like objects, where each inner object has 2 elements
    - The first element (perturb_name) must be a string.
    - The second element (value) must be numeric (int or float).

    Returns the modified dictionary with a standardized format.
    """
    if not isinstance(time_perturb_value, dict):
        raise ValueError("Input must be a dictionary.")

    for time in list(time_perturb_value.keys()):  # Iterate over keys safely
        # Check that time keys are numeric
        if not isinstance(time, (int, float)):
            raise ValueError(f"Invalid key {time}: Time keys must be integers or floats.")

        perturbations = time_perturb_value[time]

        # Ensure perturbations is list-like (but not string)
        if not is_list_like(perturbations):
            raise ValueError(f"Invalid value at time {time}: Must be list-like.")

        # If perturbations has length 2 and neither element is list-like, convert to a list of one tuple
        if len(perturbations) == 2 and not any(is_list_like(perturb) for perturb in perturbations):
            time_perturb_value[time] = [perturbations]  # Modify in place

        # Ensure perturbations is now a list-like object of list-like objects
        perturbations = time_perturb_value[time]  # Reassign after modification
        if not all(is_list_like(perturb) and len(perturb) == 2 for perturb in perturbations):
            raise ValueError(
                f"Invalid perturbation format {perturbations} at time {time}: Must be list-like objects with 2 " +
                "elements each."
            )

        for perturb_name, value in perturbations:
            # Check that the first element is a string (parameter/species name)
            if not isinstance(perturb_name, str):
                raise ValueError(f"Invalid parameter name '{perturb_name}' at time {time}: Must be a string.")

            # Check that the second element (value) is numeric (int or float)
            if not isinstance(value, (int, float)):
                raise ValueError(f"Invalid value {value} for '{perturb_name}' at time {time}: Must be a number " +
                                 "(int or float).")

    return time_perturb_value  # Return the modified dictionary


class SequentialInjections(SimulationProtocol):
    def __init__(self, solver, t_equil=None, time_perturb_value=None, adapt_equil=False, warm_start=None):
        super().__init__(solver, t_equil, adapt_equil=adapt_equil, warm_start=warm_start)
        self.time_perturb_value = {} if time_perturb_value is None else validate_time_perturb_value(time_perturb_value)
        # use a set ({}) to get unique perturb names
        perturbs = {perturb[0] for perturbations in self.time_perturb_value.values() for perturb in perturbations}
        # create a dictionary to store the indices of all perturbations (initials or param_values)
        self.perturb_idx = dict(zip(perturbs, [None for p in perturbs]))
        # store the species and parameter names, so don't have to keep generating these lists over and over
        self.sp_names = [str(sp) for sp in self.solver.model.species]
        self.par_names = [p.name for p in self.solver.model.parameters]

    def _run(self, tspan, param_values, initials):


        def save_output():
            if len(output) == 0:
                # only keep output points for t >= tspan[0]
                return_array = sim_output.all[:0]  # by default, return an empty record-style numpy array
                for idx in range(len(tspan_i)):
                    if tspan_i[idx] >= tspan[0]:
                        return_array = sim_output.all[idx:]
                        break
            else:  # append to existing output
                # remove first output point, since perturbation time is included in last tspan, if it's there
                return_array = np.append(output, sim_output.all[1:])
            # if last output point isn't in this tspan, remove it
            return return_array if is_in_array(tspan_i[-1], tspan) else return_array[:-1]

        if len(self.time_perturb_value.keys()) == 0:  # just do the default simulation protocol
            return super()._run(tspan, param_values, initials)

        # loop over sorted perturbation times, in case any are < tspan[0]
        sorted_perturb_times = sorted(self.time_perturb_value.keys())
        # set initial species concentrations if no pre-equilibration was performed
        if initials is None:
            initials = self.solver.initials[0].copy()
        # sort drug treatments by time of application and loop over them
        output = []
        pert_time_last = np.inf
        for i, pert_time in enumerate(sorted_perturb_times):
            # Only run a simulation if pert_time is > tspan[0] OR pert_time > pert_time_last AND <= tspan[0]
            if pert_time > tspan[0] or tspan[0] >= pert_time > pert_time_last:  # run a simulation
                if i == 0:  # run a simulation with no perturbation
                    tspan_i = [t for t in tspan if t < pert_time] + [pert_time]
                else:
                    tspan_i = [pert_time_last] + [t for t in tspan if pert_time_last < t < pert_time] + [pert_time]
                sim_output = self.solver.run(tspan=tspan_i, param_values=param_values, initials=initials)
                # save output
                output = save_output()
                # initials for next iteration
                initials = sim_output.species[-1]
                # if there are NaNs or +/- infs in the initials, return an array of NaNs for all time points in tspan
                # if np.any(np.isnan(initials)):
                if not np.isfinite(initials).all():
                    return np.full(len(tspan), np.nan, dtype=output.dtype)
            # save the perturbation time for the next iteration
            pert_time_last = pert_time
            # add perturbations to initials or param_values for next iteration
            for perturb, pert_value in self.time_perturb_value[pert_time]:
                if perturb in self.sp_names:
                    if self.perturb_idx[perturb] is None:
                        self.perturb_idx[perturb] = self.sp_names.index(perturb)
                    initials[self.perturb_idx[perturb]] = pert_value
                elif perturb in self.par_names:
                    if self.perturb_idx[perturb] is None:
                        self.perturb_idx[perturb] = self.par_names.index(perturb)
                    param_values[self.perturb_idx[perturb]] = pert_value
                else:
                    raise Exception("Perturbation '%s' not found in either model.species or model.parameters." % perturb)
        # final perturbation
        tspan_i = [pert_time_last] + [t for t in tspan if t > pert_time_last]
        sim_output = self.solver.run(tspan=tspan_i, param_values=param_values, initials=initials)

        return save_output()


class ParallelExperiments(SimulationProtocol):
    # noinspection PyMissingConstructor
    def __init__(self, solver, t_equil=None, time_perturb_value=None, scale_by_eidx_time=None, adapt_equil=False,
                 warm_start=None):
        # if a dict is passed, wrap it in a list
        if isinstance(time_perturb_value, dict):
            time_perturb_value = [time_perturb_value]
        # create SequentialInjections objects to run simulations
        self.sim_protocols = []
        for tpv in time_perturb_value:
            self.sim_protocols.append(SequentialInjections(solver, t_equil, tpv, adapt_equil=adapt_equil,
                                                           warm_start=warm_start))
        # dict with observables as keys and tuples with experiment index and times of data points to scale by
        self.scale_by_eidx_time = {} if scale_by_eidx_time is None else scale_by_eidx_time
        # Example 1: Divide 'pSmad23' values by value of 'pSmad23' in expt 0 at t=14
        #            scale_by_eidx_time = {'pSmad23': {'eidx': 0, 'time': 14}}
        # Example 2: Divide 'ps3N' and 'ps3C' values by value of 'ps3N' in expt 0 at t=7200
        #            scale_by_eidx_time = {'ps3N': {'eidx': 0, 'time': 7200, 'other_obs': ['ps3C']}}
        # Example 3: Divide 'Tumor_tot' values by value of 'Tumor_tot' in expt 0 at t=14 and set equal to max of that
        #            value and a user-defined threshold
        #            scale_by_eidx_time = {'Tumor_tot': {'eidx': 0, 'time': 14,
        #                                  'scale_func': lambda val, scale: max(val / scale, 0.5)}}}

    def run(self, tspan, param_values):
        # run simulations
        output = []
        for protocol in self.sim_protocols:
            output.append(protocol.run(tspan=tspan, param_values=param_values.copy()))
        # scale output arrays
        for obs in self.scale_by_eidx_time.keys():
            e_idx = self.scale_by_eidx_time[obs]['eidx'] # expt index
            t_idx = find_closest_index(tspan, self.scale_by_eidx_time[obs]['time']) # time pt index
            scale_val = output[e_idx][obs][t_idx]  # value to scale by
            # check if there are other observables to scale by this value
            other_obs = self.scale_by_eidx_time[obs].get('other_obs', [])
            # get scaling function to use (default is truediv)
            scale_func = self.scale_by_eidx_time[obs].get('scale_func', truediv)
            for out in output:
                for o in [obs] + other_obs:
                    try:  # Try to apply the scaling function to the entire output array
                        out[o] = scale_func(out[o], scale_val)
                    except ValueError:  # if that doesn't work, apply it element-by-element
                        out[o] = np.array([scale_func(x, scale_val) for x in out[o]])
        # concatenate output arrays
        output = np.concatenate(output)

        return output


class ScaleBkProtocol(object):

    def __init__(self, sim_protocol, observables, expt_data):
        self.sim_protocol = sim_protocol
        self.observables = [observables] if isinstance(observables, str) else [obs for obs in observables]
        self.expt_data = expt_data
        self.fit_Bk_func = self._fit_Bk_weighted if 'stderr' in self.expt_data.columns else self._fit_Bk
        self.t_data = np.sort(self.expt_data['time'].unique())
        self.tspan_idxs = None
        self._cached_tspan = None
        self.tspan_mask = {}
        for obs in self.expt_data['observable'].unique():
            t_data_obs = np.sort(self.expt_data[self.expt_data['observable'] == obs]['time'].unique())
            self.tspan_mask[obs] = np.searchsorted(self.t_data, t_data_obs)

    @staticmethod
    def _fit_Bk(y_sim, expt_data):
        y_data = expt_data['average'].to_numpy()
        return np.sum(y_sim * y_data) / np.sum(y_sim ** 2)

    @staticmethod
    def _fit_Bk_weighted(y_sim, expt_data):
        y_data = expt_data['average'].to_numpy()
        sigma = expt_data['stderr'].to_numpy()
        w = 1 / sigma ** 2
        return np.sum(w * y_sim * y_data) / np.sum(w * y_sim ** 2)

    def run(self, tspan, param_values):
        # determine time point indices whenever tspan changes
        if self._cached_tspan is None or not np.array_equal(tspan, self._cached_tspan):
            self.tspan_idxs = [find_exact_index(tspan, t) for t in self.t_data]
            self._cached_tspan = np.array(tspan, copy=True)
        output_all = self.sim_protocol.run(tspan, param_values)
        for obs in self.observables:
            y_sim = output_all[obs][self.tspan_idxs][self.tspan_mask[obs]]
            expt_data_obs = self.expt_data[self.expt_data['observable'] == obs]
            B_k = self.fit_Bk_func(y_sim, expt_data_obs)
            output_all[obs] *= B_k
        return output_all


class Canon2008Protocol(SimulationProtocol):
    """
    Protocol for Canon et al. (2008) OC-score constraints.

    Runs three parallel simulations:
        0: PBS
        1: OPG-Fc 0.3 mg/kg
        2: OPG-Fc 3.0 mg/kg

    Assumes the model contains:
        Observable('C_obs', ...)
        Expression('OC_score', C_obs)

    The protocol post-processes OC_score so it can be compared to pseudo-data rows in the calibration CSV.
    """

    def __init__(self, solver, t_equil=None, time_perturb_value=None, thresh=1, adapt_equil=False, warm_start=None):
        if isinstance(time_perturb_value, dict):
            time_perturb_value = [time_perturb_value]

        if len(time_perturb_value) != 3:
            raise ValueError(
                "Canon2008Protocol expects exactly three protocols: PBS, OPG-Fc 0.3 mg/kg, and OPG-Fc 3.0 mg/kg.")

        self.sim_protocols = [SequentialInjections(solver, t_equil, tpv, adapt_equil=adapt_equil, warm_start=warm_start)
                              for tpv in time_perturb_value]
        self.thresh = thresh  # threshold for OC concentration considered significantly greater than zero


    def run(self, tspan, param_values):
        # Run the three underlying experiments
        # 0: PBS-Tumor Control, 1: Canon2008_B, OPG-Fc 0.3 mg/kg Preventative, 2: OPG-Fc 3.0 mg/kg Preventative
        output = [protocol.run(tspan=tspan, param_values=param_values) for protocol in self.sim_protocols]

        # OC_score_PBS = OC_PBS / OC_03
        # OC_score_03  = np.minimum(0, OC_03 - 1.0)
        # OC_score_30  = OC_30

        # Constraint 1: OC concentration for PBS should exceed that for OPG-FC 0.3 mg/kg by a certain amount
        output[0]['OC_score'] /= output[1]['OC_score']

        # Constraint 2: OC concentration for OPG-FC 0.3 mg/kg should be significantly greater than zero
        output[1]['OC_score'] = np.minimum(0, output[1]['OC_score'] - 1.0)

        # Constraint 3: OC concentration for OPG-FC 3.0 mg/kg should be zero
        # NO CHANGE TO 'OC_score' EXPRESSION NEEDED

        # Concatenate outputs, same as ParallelExperiments
        return np.concatenate(output)


if __name__ == "__main__":
    from MODELS.TIBD_PopD_v1 import model
    from MODULES.perturbations import add_bisphosphonate_components
    from pysb.simulator import ScipyOdeSimulator
    import os
    import matplotlib.pyplot as plt

    # read in experimental data
    datafile = os.path.join('..', 'DATA', 'TIBD_PopD_Data.csv')
    data = np.genfromtxt(datafile, dtype=None, delimiter=',', names=True, encoding="utf_8_sig")
    print(data.dtype.names)

    observables = np.unique([d['observable'] for d in data if d['expt_id'] == 'B'])
    for obs in observables:
        plt.figure(obs, constrained_layout=True)
        expts = np.unique([d['alt_expt_id'] for d in data if d['observable'] == obs and d['expt_id'] == 'B'])
        for expt in expts:
            xvals = [d['time'] for d in data if d['observable'] == obs and d['alt_expt_id'] == expt]
            yvals = [d['average'] for d in data if d['observable'] == obs and d['alt_expt_id'] == expt]
            stderr = [d['stderr'] for d in data if d['observable'] == obs and d['alt_expt_id'] == expt]
            plt.errorbar(xvals, yvals, yerr=stderr, fmt='o', ms=8, capsize=6, label=expt)
        time_units = np.unique([d['time_units'] for d in data if d['observable'] == obs])
        amount_units = np.unique([d['amount_units'] for d in data if d['observable'] == obs])
        plt.xlabel('time (%s)' % time_units[0])
        plt.ylabel('%s (%s)' % (obs, amount_units[0]))
        plt.legend(loc='best')

    # plt.show()
    # quit()

    # run simulations
    add_bisphosphonate_components()

    sim = ScipyOdeSimulator(model)

    # Experiment A
    # tumor_injection = SequentialInjections(sim, t_equil=500, time_perturb_value={0: ('Tumor()', 1)})

    # Experiment B
    time_perturb_value = [{0: ('Tumor()', 1)},
                          {0: ('Tumor()', 1), 6: ('Bisphos()', 1)}]
    # scale by output at t=14 in expt 0
    threshold = np.mean([d['average'] for d in data if d['observable'] == 'Tumor_tot' and
                         d['alt_expt_id'] == 'Johnson2011 (ZA-Tumor)' and d['time'] in [14, 21]])
    # threshold = 0
    print('detection threshold:', threshold)
    scale_by_eidx_time = \
        {'Tumor_tot': {'eidx': 0, 'time': 14, 'scale_func': lambda value, scale: max(value / scale, threshold)}}
    multi_exp_injection = ParallelExperiments(sim, t_equil=500, time_perturb_value=time_perturb_value,
                                              scale_by_eidx_time=scale_by_eidx_time)

    # tspan = np.array([0, 6, 7, 14, 21, 28])
    tspan = np.linspace(0, 28, 281)
    result = multi_exp_injection.run(tspan=tspan, param_values=sim.param_values[0])

    # Experiment C
    # bisphos_injection = SequentialInjections(sim, t_equil=500, time_perturb_value={6: ('Bisphos()', 1)})

    '''
    tspan_mask = {
        'Bone_tot': [[True, False, True, True, True, True], [True, True, True, True, True, True]],
        'Tumor_tot': [[False, False, False, True, True, True], [False, False, False, True, True, True]],
    }
    '''

    for obs in observables:
        plt.figure(obs)
        colors = [line.get_color() for i, line in enumerate(plt.gca().get_lines()) if i % 3 == 0]
        # for i, yvals in enumerate(result[obs].reshape(len(tspan_mask[obs]), -1)):
        #     plt.plot(tspan[tspan_mask[obs][i]], yvals[tspan_mask[obs][i]], lw=2, color=colors[i])
        for i, yvals in enumerate(result[obs].reshape(-1, len(tspan))):
            plt.plot(tspan, yvals, lw=2, color=colors[i])
        plt.ylim(bottom=-0.1)

    plt.show()

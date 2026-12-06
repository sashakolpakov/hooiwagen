import Problem
import Quadratic
import Gluing
import Gaussian
import Tower
import Budget
import RamifiedProblem
import ScalarTransport
import ScalarLift
import ScalarSectorExample
import OrbitCircuit
import UniformUnion
import OrthogonalBlocks
import QuarticReduction
import Prime17
import ExactEnumeration
import DyadicUnits
import PhaseTowerProblem
import GibbsFinite
import ReplicaConsistency
import ClassTower
import IntegralMixing
import TraceNormLift
import GraphModule
import RamifiedSurjectivity
import SmallModulusRecovery
import GibbsCooling
import BinaryRamified
import OddDualCertificate
import NonfreeCharacteristicData
import GeometricIsolation

#print axioms Rumor.GeometricIsolation.dot_add_left
#print axioms Rumor.GeometricIsolation.dot_scale_left
#print axioms Rumor.GeometricIsolation.dot_sub_right
#print axioms Rumor.GeometricIsolation.dot_self
#print axioms Rumor.GeometricIsolation.normSq_sub
#print axioms Rumor.GeometricIsolation.normSq_sub_comm
#print axioms Rumor.GeometricIsolation.normSq_add_scale
#print axioms Rumor.GeometricIsolation.gaussian_translation_exponent
#print axioms Rumor.GeometricIsolation.equal_radius_inner
#print axioms Rumor.GeometricIsolation.translated_winner_margin
#print axioms Rumor.GeometricIsolation.translated_cells_disjoint
#print axioms Rumor.GeometricIsolation.radial_gap_stable
#print axioms Rumor.GeometricIsolation.no_promotion
#print axioms Rumor.GeometricIsolation.recovery_error_window

#print axioms Rumor.NonfreeCharacteristic.form_nonnegative
#print axioms Rumor.NonfreeCharacteristic.certificate_checked
#print axioms Rumor.NonfreeCharacteristic.no_bounded_input

#print axioms Rumor.BinaryRamified.unit_affine_mem
#print axioms Rumor.BinaryRamified.unit_affine_bounded_iff
#print axioms Rumor.BinaryRamified.product_factor_units
#print axioms Rumor.BinaryRamified.embedding_product_window

#print axioms Rumor.OddDualCertificate.odd_square_lower
#print axioms Rumor.OddDualCertificate.complementary_step
#print axioms Rumor.OddDualCertificate.odd_dot_mod_two
#print axioms Rumor.OddDualCertificate.odd_dot_square_lower
#print axioms Rumor.OddDualCertificate.weighted_odd_squares_lower
#print axioms Rumor.OddDualCertificate.certificate_lower
#print axioms Rumor.OddDualCertificate.orbit_certificate_lower
#print axioms Rumor.OddDualCertificate.divisible_rounding
#print axioms Rumor.OddDualCertificate.dual_trace_cap
#print axioms Rumor.OddDualCertificate.characteristic_shift_mod_eight
#print axioms Rumor.OddDualCertificate.dimension_thirtytwo_cap
#print axioms Rumor.OddDualCertificate.affine_rounding
#print axioms Rumor.OddDualCertificate.ramified_affine_parity

#print axioms Rumor.GibbsCooling.filter_composition
#print axioms Rumor.GibbsCooling.filter_minimum_mass
#print axioms Rumor.GibbsCooling.filter_lower_mass
#print axioms Rumor.GibbsCooling.filter_lower_mass_le
#print axioms Rumor.GibbsCooling.normalized_joint_mass
#print axioms Rumor.GibbsCooling.stage_probabilities_telescope
#print axioms Rumor.GibbsCooling.stage_point_lower

#print axioms Rumor.SmallModulusRecovery.one_sub_geometric
#print axioms Rumor.SmallModulusRecovery.one_sub_geometric_cyclotomic
#print axioms Rumor.SmallModulusRecovery.kernel_modulus_iff
#print axioms Rumor.SmallModulusRecovery.same_fiber_iff
#print axioms Rumor.SmallModulusRecovery.quadraticForm_neg
#print axioms Rumor.SmallModulusRecovery.quadraticForm_parallelogram
#print axioms Rumor.SmallModulusRecovery.quarter_turn_energy
#print axioms Rumor.SmallModulusRecovery.action_power_isometry
#print axioms Rumor.SmallModulusRecovery.ramified_double_energy
#print axioms Rumor.SmallModulusRecovery.primitive_gap_lower_bound
#print axioms Rumor.SmallModulusRecovery.determinant_radius_gap
#print axioms Rumor.SmallModulusRecovery.unique_short_lift
#print axioms Rumor.SmallModulusRecovery.dualPair_sub
#print axioms Rumor.SmallModulusRecovery.dualPair_neg_left
#print axioms Rumor.SmallModulusRecovery.orbital_adjacent_phase
#print axioms Rumor.SmallModulusRecovery.geometric_adjacent_phase

#print axioms Rumor.TraceNormLift.reciprocal_product_bound
#print axioms Rumor.TraceNormLift.trace_threshold
#print axioms Rumor.TraceNormLift.shifted_trace_threshold
#print axioms Rumor.TraceNormLift.threshold_window
#print axioms Rumor.TraceNormLift.determinant_gap
#print axioms Rumor.GraphModule.graph_le_affine_iff
#print axioms Rumor.GraphModule.graph_projection_bijective
#print axioms Rumor.GraphModule.graph_of_projection
#print axioms Rumor.Ramified.one_sub_not_surjective

#print axioms Rumor.IntegralMixing.product_sum_square
#print axioms Rumor.IntegralMixing.product_sum_lower
#print axioms Rumor.IntegralMixing.no_small_product

#print axioms Rumor.ClassTower.extension_kernel_coprime
#print axioms Rumor.ClassTower.order_seventeen_survives
#print axioms Rumor.ClassTower.no_order_two_image

#print axioms Rumor.QuadraticLattice.projections_equal
#print axioms Rumor.QuadraticLattice.kernels_equal
#print axioms Rumor.QuadraticLattice.square_relation
#print axioms Rumor.Gluing.combine_fiber_minima
#print axioms Rumor.Gluing.shortest_of_dominating_candidates
#print axioms Rumor.Gaussian.generator_is_shortest
#print axioms Rumor.Gaussian.membership_iff_syndrome
#print axioms Rumor.Gaussian.first_kernel
#print axioms Rumor.Gaussian.second_kernel
#print axioms Rumor.Gaussian.quotient_card
#print axioms Rumor.Gaussian.quotient_size_at_power
#print axioms Rumor.Tower.generator_is_shortest
#print axioms Rumor.restrictedRank_eq
#print axioms Rumor.treeBudget_le
#print axioms Rumor.Ramified.dyadic_binomial
#print axioms Rumor.Ramified.ramified_power
#print axioms Rumor.Ramified.exact_svp_from_affine_cosets
#print axioms Rumor.Ramified.best_from_one_optimal
#print axioms Rumor.Problem.IntegralCyclotomicLattice.ramified_deep_layer
#print axioms Rumor.Problem.IntegralCyclotomicLattice.svp_from_ramified_coset_minimizers
#print axioms Rumor.ScalarTransport.shortest_transport
#print axioms Rumor.ScalarTransport.hadamard_image
#print axioms Rumor.ScalarTransport.quadratic_diagonalization
#print axioms Rumor.ScalarLift.twist_cyclotomic
#print axioms Rumor.ScalarLift.twist_isometry
#print axioms Rumor.ScalarLift.lift_shortest
#print axioms Rumor.ScalarLift.recover_shortest
#print axioms Rumor.ScalarSectors.symmetrizer_square
#print axioms Rumor.ScalarSectors.orientation_removed
#print axioms Rumor.ScalarSectors.twirl_compression
#print axioms Rumor.ScalarSectors.compressed_orientation
#print axioms Rumor.ScalarSectors.compressed_negation
#print axioms Rumor.ScalarSectors.orbit_convolution
#print axioms Rumor.ScalarSectors.coherent_composition
#print axioms Rumor.ScalarSectors.commuting_observable_preserved
#print axioms Rumor.ScalarSectorExample.compressed_inverse_entry
#print axioms Rumor.ScalarSectorExample.compressed_not_translation_group
#print axioms Rumor.Problem.IntegralCyclotomicLattice.scalar_full_period
#print axioms Rumor.Problem.IntegralCyclotomicLattice.scalar_orbit_injective
#print axioms Rumor.Problem.IntegralCyclotomicLattice.scalar_orbit_shortest
#print axioms Rumor.OrbitCircuit.support_step
#print axioms Rumor.OrbitCircuit.forward_periodic
#print axioms Rumor.OrbitCircuit.permutation
#print axioms Rumor.OrbitCircuit.preserves_energy
#print axioms Rumor.Problem.IntegralCyclotomicLattice.scalarBoxPermutation_energy
#print axioms Rumor.UniformUnion.overlap_pos_iff
#print axioms Rumor.UniformUnion.support_card_lower
#print axioms Rumor.UniformUnion.corrected_indicator
#print axioms Rumor.UniformUnion.corrected_mass
#print axioms Rumor.OrthogonalBlocks.lift_shortest
#print axioms Rumor.OrthogonalBlocks.recover_shortest
#print axioms Rumor.QuarticReduction.reduced_lower_bound
#print axioms Rumor.QuarticReduction.unitPlus_energy
#print axioms Rumor.QuarticReduction.unitMinus_energy
#print axioms Rumor.QuarticReduction.exactSVP_correct
#print axioms Rumor.QuarticReduction.positive_step_contracts
#print axioms Rumor.QuarticReduction.negative_step_contracts
#print axioms Rumor.QuarticReduction.iteration_budget
#print axioms Rumor.Prime17.divisor_inverse
#print axioms Rumor.Prime17.norm_identity
#print axioms Rumor.Prime17.energy_identity
#print axioms Rumor.Prime17.divisor_membership_iff
#print axioms Rumor.Prime17.strict_descent
#print axioms Rumor.Prime17.shortest_not_divisible
#print axioms Rumor.Prime17.odd_power_shortest_not_divisible
#print axioms Rumor.ExactEnumeration.interval_sound
#print axioms Rumor.ExactEnumeration.check_sound
#print axioms Rumor.DyadicCounterexample.certificate_checked
#print axioms Rumor.DyadicCounterexample.squares_eq
#print axioms Rumor.DyadicCounterexample.bounded_character
#print axioms Rumor.DyadicCounterexample.original_model_shortest
#print axioms Rumor.DyadicCounterexample.no_dyadic_shortest
#print axioms Rumor.DyadicCounterexample.dyadic_minimum
#print axioms Rumor.PhaseTower.geometric_twist_even
#print axioms Rumor.PhaseTower.geometric_twist_odd
#print axioms Rumor.CoherentPhaseTower.phase_even_with_offset
#print axioms Rumor.CoherentPhaseTower.phase_odd_with_offset
#print axioms Rumor.CoherentPhaseTower.amplitude_even_with_offset
#print axioms Rumor.CoherentPhaseTower.amplitude_odd_with_offset
#print axioms Rumor.CoherentPhaseTower.cyclicPowerEquiv
#print axioms Rumor.CoherentPhaseTower.regroup
#print axioms Rumor.CoherentPhaseTower.outcomePairs_card
#print axioms Rumor.CoherentPhaseTower.regroup_cyclic_inverse
#print axioms Rumor.CoherentPhaseTower.deterministicCopies_eq
#print axioms Rumor.Problem.dualPair_adjoint
#print axioms Rumor.Problem.IntegralCyclotomicLattice.dualAction_periodic
#print axioms Rumor.Problem.IntegralCyclotomicLattice.phase_lift_even
#print axioms Rumor.Problem.IntegralCyclotomicLattice.phase_lift_odd
#print axioms Rumor.Problem.IntegralCyclotomicLattice.phase_lift_shortest
#print axioms Rumor.Problem.IntegralCyclotomicLattice.phase_lift_cyclotomic
#print axioms Rumor.GibbsLift.shifted_rejection_weight
#print axioms Rumor.GibbsLift.shifted_rejection_probability
#print axioms Rumor.GibbsLift.conditionalShortest_not_increased
#print axioms Rumor.GibbsLift.conditionalShortest_double_strict
#print axioms Rumor.GibbsSpectral.euclidean_lower_bound
#print axioms Rumor.GibbsSpectral.shifted_weight_correct
#print axioms Rumor.ReplicaConsistency.independent_ne_shared
#print axioms Rumor.GibbsFinite.conditional_minimum_lower
#print axioms Rumor.GibbsFinite.Norm97.decode_covers_shortest
#print axioms Rumor.GibbsFinite.Norm97.proposal_partition
#print axioms Rumor.GibbsFinite.Norm97.acceptance_probability
#print axioms Rumor.GibbsFinite.Norm97.acceptance_mass_lower
#print axioms Rumor.GibbsFinite.Norm97.acceptance_mass_upper
#print axioms Rumor.GibbsFinite.Norm97.accepted_conditional_minimum
#print axioms Rumor.GibbsFinite.Norm97.finite_temperature_accuracy
#print axioms Rumor.GibbsFinite.Norm97.amplification_budget
#print axioms Rumor.GibbsFinite.Norm97.sampler_round_lower
#print axioms Rumor.GibbsFinite.Norm97.total_error_budget
#print axioms Rumor.RotationAmplification.norm_orbit
#print axioms Rumor.RotationAmplification.mass_telescope
#print axioms Rumor.RotationAmplification.mass_deviation_bound
#print axioms Rumor.RotationAmplification.mixed_round_lower

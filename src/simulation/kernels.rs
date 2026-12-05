use crate::simulation::accessgpuspins::{get_array_index, pos_from_index};
use crate::simulation::field::{get_external_field, get_thermal_field};
use crate::simulation::interactions::GPUInteractions;
use crate::simulation::llg::llg_predict;
use crate::utils::vec3::*;
use cubecl::prelude::*;

/// Layer 1: derivative of the spin at site `i`, with neighbours read from `state`.
#[cube]
fn eval_deriv<F: Float>(
    interactions_data: &GPUInteractions,
    state: &Array<F>,
    i: u32,
    layers: u32, x_cells: u32, y_cells: u32,
    num_interactions: u32,
    timestep: f32, anisotropy_strength: f32, alpha: f32,
    applied_field_x: f32, applied_field_y: f32, applied_field_z: f32,
    site_magnetic_moment: f32,
    osc_multiplier: f32, antenna_size: f32,
    osc_field_x: f32, osc_field_y: f32, osc_field_z: f32,
    antenna_x: f32, antenna_y: f32,
    global_rng_state: u32, temperature_factor: f32,
    st_b_dl: f32, st_b_fl: f32,
    st_sigma_x: f32, st_sigma_y: f32, st_sigma_z: f32,
) -> (usize, Vec3<F>) {
    let (layer, uc_x, uc_y, site) = pos_from_index(i, x_cells, y_cells);

    let b_applied = Vec3::<F> {
        x: F::cast_from(applied_field_x),
        y: F::cast_from(applied_field_y),
        z: F::cast_from(applied_field_z),
    };
    let oscillation_vector = Vec3::<F> {
        x: F::cast_from(osc_field_x),
        y: F::cast_from(osc_field_y),
        z: F::cast_from(osc_field_z),
    };
    let st_sigma = Vec3::<F> {
        x: F::cast_from(st_sigma_x),
        y: F::cast_from(st_sigma_y),
        z: F::cast_from(st_sigma_z),
    };

    let fract_x = uc_x as f32 / x_cells as f32;
    let fract_y = uc_y as f32 / y_cells as f32;
    let fract_dx = antenna_x - fract_x;
    let fract_dy = antenna_y - fract_y;

    let dx = x_cells as f32 * 5.105f32 * fract_dx;
    let dy = y_cells as f32 * 8.842f32 * fract_dy;

    let radius_sq = dx * dx + dy * dy;
    let antenna_factor = osc_multiplier * (-radius_sq/(2.0f32*antenna_size*antenna_size)).exp();

    let b_ext = get_external_field(
        antenna_factor,
        &oscillation_vector, &b_applied,
    );
    let b_therm = get_thermal_field(
        layer, uc_x, uc_y, site,
        global_rng_state, F::cast_from(temperature_factor),
    );

    // only the derivative is needed, the spin output of llg_predict is unused
    let (_spin, deriv) = llg_predict(
        interactions_data, state,
        layers, x_cells, y_cells,
        timestep, anisotropy_strength, alpha,
        layer, uc_x, uc_y, site,
        num_interactions,
        site_magnetic_moment,
        &vec3_add(&b_therm, &b_ext),
        st_b_dl*antenna_factor, st_b_fl*antenna_factor, &st_sigma,
    );

    let spindex = get_array_index(layer, uc_x, uc_y, site, x_cells, y_cells);
    (spindex, deriv)
}

/// Layer 2: one RK4 stage, selected at compile time.
///   stage 0: k1 at spins       -> accum = k1,       state_out = y + dt/2 * k1
///   stage 1: k2 at state_in    -> accum += 2*k2,    state_out = y + dt/2 * k2
///   stage 2: k3 at state_in    -> accum += 2*k3,    state_out = y + dt   * k3
///   stage 3: k4 at state_in    -> spins = norm(y + dt/6 * (accum + k4))
#[cube(launch_unchecked)]
pub fn rk4_stage<F: Float>(
    interactions_data: &GPUInteractions,
    spins: &mut Array<F>,
    state_in: &Array<F>,
    state_out: &mut Array<F>,
    accum: &mut Array<F>,
    mask: &Array<u32>,
    layers: u32, x_cells: u32, y_cells: u32,
    dispatch_width: u32,
    num_spins: u32,
    num_interactions: u32,
    timestep: f32, anisotropy_strength: f32, alpha: f32,
    applied_field_x: f32, applied_field_y: f32, applied_field_z: f32,
    site_magnetic_moment: f32,
    osc_multiplier: f32, antenna_size: f32,
    osc_field_x: f32, osc_field_y: f32, osc_field_z: f32,
    antenna_x: f32, antenna_y: f32,
    global_rng_state: u32, temperature_factor: f32,
    st_b_dl: f32, st_b_fl: f32,
    st_sigma_x: f32, st_sigma_y: f32, st_sigma_z: f32,
    #[comptime] stage: u32,
) {
    let i = ABSOLUTE_POS_Y * dispatch_width + ABSOLUTE_POS_X;

    if i < num_spins && mask[i as usize] == 1 {
        // stage 0 evaluates at y itself, later stages at the intermediate state
        let (spindex, k) = if comptime!(stage == 0) {
            eval_deriv::<F>(
                interactions_data, spins, i,
                layers, x_cells, y_cells, num_interactions,
                timestep, anisotropy_strength, alpha,
                applied_field_x, applied_field_y, applied_field_z,
                site_magnetic_moment, osc_multiplier, antenna_size,
                osc_field_x, osc_field_y, osc_field_z,
                antenna_x, antenna_y,
                global_rng_state, temperature_factor,
                st_b_dl, st_b_fl,
                st_sigma_x, st_sigma_y, st_sigma_z,
            )
        } else {
            eval_deriv::<F>(
                interactions_data, state_in, i,
                layers, x_cells, y_cells, num_interactions,
                timestep, anisotropy_strength, alpha,
                applied_field_x, applied_field_y, applied_field_z,
                site_magnetic_moment, osc_multiplier, antenna_size,
                osc_field_x, osc_field_y, osc_field_z,
                antenna_x, antenna_y,
                global_rng_state, temperature_factor,
                st_b_dl, st_b_fl,
                st_sigma_x, st_sigma_y, st_sigma_z,
            )
        };

        let y = vec3_load::<F>(spins, spindex);
        let dt = F::cast_from(timestep);

        if comptime!(stage == 0) {
            vec3_store::<F>(accum, spindex, &k);
            let s = vec3_add(&y, &vec3_scalar_multiply(dt * F::cast_from(0.5_f32), &k));
            vec3_store::<F>(state_out, spindex, &s);
        } else if comptime!(stage == 1) {
            let acc = vec3_load::<F>(accum, spindex);
            let acc = vec3_add(&acc, &vec3_scalar_multiply(F::cast_from(2.0_f32), &k));
            vec3_store::<F>(accum, spindex, &acc);
            let s = vec3_add(&y, &vec3_scalar_multiply(dt * F::cast_from(0.5_f32), &k));
            vec3_store::<F>(state_out, spindex, &s);
        } else if comptime!(stage == 2) {
            let acc = vec3_load::<F>(accum, spindex);
            let acc = vec3_add(&acc, &vec3_scalar_multiply(F::cast_from(2.0_f32), &k));
            vec3_store::<F>(accum, spindex, &acc);
            let s = vec3_add(&y, &vec3_scalar_multiply(dt, &k));
            vec3_store::<F>(state_out, spindex, &s);
        } else {
            let total = vec3_add(&vec3_load::<F>(accum, spindex), &k);
            let updated = vec3_norm(&vec3_add(
                &y,
                &vec3_scalar_multiply(dt / F::cast_from(6.0_f32), &total),
            ));
            // safe in place: neighbours were read from state_in, not spins
            vec3_store::<F>(spins, spindex, &updated);
        }
    }
}

#[cube(launch_unchecked)]
pub fn sample_spins<F: Float>(
    spins: &Array<F>,
    indices: &Array<u32>,
    sample: &mut Array<F>,
    write_index: u32,
) {
    let i = ABSOLUTE_POS;
    let index = indices[i] as usize;
    let sample_index = write_index as usize + i;

    sample[3 * sample_index] = spins[3 * index];
    sample[3 * sample_index + 1] = spins[3 * index + 1];
    sample[3 * sample_index + 2] = spins[3 * index + 2];
}

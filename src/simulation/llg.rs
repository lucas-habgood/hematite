use crate::utils::constants::*;
use crate::utils::vec3::*;
use cubecl::prelude::*;
use crate::simulation::accessgpuspins::get_spin;
use crate::simulation::field::{get_anisotropy_field, get_interaction_field, get_spin_torque_field};
use crate::simulation::interactions::GPUInteractions;

#[cube]
fn llg_derivative<F: Float>(
    s: &Vec3<F>,
    b_eff: &Vec3<F>,
    alpha: F
) -> Vec3<F> {
    let prefactor:F = F::cast_from(GYROMAGNETIC_RATIO)/(F::cast_from(1.0_f32)+alpha*alpha);
    let s_cross_b = vec3_cross(s, b_eff);
    let llg_derivative = vec3_scalar_multiply(
        -prefactor, &vec3_add(
            &s_cross_b,
            &vec3_scalar_multiply(
                alpha,
                &vec3_cross(s, &s_cross_b)
            )
        )
    );
    llg_derivative
}

#[cube]
pub fn llg_predict<F: Float>(
    interactions_data: &GPUInteractions, spins: &Array<F>,
    layers: u32, x_cells: u32, y_cells: u32,
    timestep:f32, anisotropy_strength:f32, alpha:f32,
    layer:u32, uc_x:u32, uc_y:u32, site:u32,
    num_interactions:u32,
    site_magnetic_moment:f32,
    b_ext:&Vec3<F>,
    st_b_dl:f32, st_b_fl:f32,
    st_sigma:&Vec3<F>,
) -> (Vec3<F>, Vec3<F>) {
    let dt=F::cast_from(timestep);
    let alpha_f=F::cast_from(alpha);
    // independent of current site spin
    let interaction_field = get_interaction_field(
        interactions_data, &spins,
        layer, uc_x, uc_y, site,
        layers, x_cells, y_cells,
        site_magnetic_moment, num_interactions
    );
    let constant_field = vec3_add(&interaction_field, b_ext);

    let spin = get_spin(
        &spins,
        layer, uc_x, uc_y, site, x_cells, y_cells
    );

    let anisotropy_field = get_anisotropy_field(
        &spin,
        F::cast_from(anisotropy_strength),
        site_magnetic_moment,
    );
    let st_field = get_spin_torque_field(
        &spin, st_sigma,
        st_b_dl, st_b_fl,
    );
    let varying_field = vec3_add(&anisotropy_field, &st_field);

    let b_eff = vec3_add(&constant_field, &varying_field);
    let derivative = llg_derivative(&spin, &b_eff, alpha_f);

    let pred_spin = vec3_norm(&vec3_add(
        &vec3_scalar_multiply(dt, &derivative),
        &spin
    ));

    (pred_spin, derivative)
}

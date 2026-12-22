/* C interface of CONTACT-rs: one wheel on its rail, placed by profile markers.
 *
 * SI units throughout. Vectors and rotation matrices are components in the caller's track frame:
 * x forward, y to the right, z down. A rotation matrix takes local components into the track
 * frame and is stored by columns. Velocities are those of the motion relative to inertial space.
 * The rail stands still.
 *
 * A model is immutable and may be shared by threads. Each thread brings a workspace of its own.
 * The same input gives the same output to the last bit in any workspace. */
#ifndef CONTACT_RS_H
#define CONTACT_RS_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

#define CONTACT_RS_LEFT 0
#define CONTACT_RS_RIGHT 1

typedef struct contact_rs_model contact_rs_model;
typedef struct contact_rs_workspace contact_rs_workspace;

typedef struct contact_rs_settings {
    /* Distance of the wheel profile's origin from the axle, m. */
    double nominal_radius;
    /* Both bodies, Pa. */
    double youngs_modulus;
    double poisson_ratio;
    double friction_coefficient;
    /* Steps of the potential contact grid along the rail and across it, m. */
    double longitudinal_step;
    double lateral_step;
    /* Relative tolerance of the normal and tangential iterations. */
    double tolerance;
    /* Iterations of one NormCG or SteadyGS run, and outer iterations of the tangential problem. */
    size_t inner_iteration_limit;
    size_t outer_iteration_limit;
    /* Limit of the elements of one patch's grid, in effect from 100 on: while a grid reaches it,
     * the step is doubled in each direction that has more than ten elements. */
    size_t element_limit;
} contact_rs_settings;

typedef struct contact_rs_wheel {
    /* CONTACT_RS_LEFT or CONTACT_RS_RIGHT. Profiles are mirrored for the side, markers are not. */
    int32_t side;
    /* Rail profile marker: x along the rail, y to the right, z down. */
    double rail_origin[3];
    double rail_rotation[9];
    /* Wheel profile marker: its origin on the axle, y along the axle to the right, no spin. */
    double wheel_origin[3];
    double wheel_rotation[9];
    /* Velocity of the wheel marker's origin, m/s, and the wheel's angular velocity with its
     * spin, rad/s. */
    double wheel_velocity[3];
    double wheel_angular_velocity[3];
} contact_rs_wheel;

/* What one loaded patch does to the wheel. */
typedef struct contact_rs_patch {
    /* Reference point of the force and moment, m. */
    double point[3];
    /* Force of the rail on the wheel, N, and its moment about the point, N m. */
    double force[3];
    double moment[3];
    /* Contact frame: x along the rail, z into the rail. */
    double rotation[9];
    /* Of the wheel relative to the rail in the contact frame, over the speed below: longitudinal,
     * lateral, and spin in 1/m. All zero for a wheel that stands. */
    double creepage[3];
    /* Reference speed of the creepages, m/s. */
    double speed;
    /* Grid steps this patch was solved with, m. */
    double step[2];
} contact_rs_patch;

/* The profiles are right-side views, y to the outside of the track and z down, as point_count
 * pairs (y, z) in metres, in either order. Returns NULL on failure.
 *
 * A failing call writes its reason, cut to fit and null-terminated, into `error` when
 * `error_capacity` is not zero. */
contact_rs_model* contact_rs_model_create(const contact_rs_settings* settings,
                                          const double* rail_points, size_t rail_point_count,
                                          const double* wheel_points, size_t wheel_point_count,
                                          char* error, size_t error_capacity);
void contact_rs_model_destroy(contact_rs_model* model);

contact_rs_workspace* contact_rs_workspace_create(void);
void contact_rs_workspace_destroy(contact_rs_workspace* workspace);

/* Solves `wheel_count` wheels. The patches of wheel i are written from
 * patches[i * patch_capacity] on, and patch_counts[i] is their number: zero where the wheel is
 * clear of the rail.
 *
 * Returns 0 on success. Otherwise nothing written is to be used: a wheel has more loaded patches
 * than `patch_capacity`, its search or solve failed, or an iteration stopped at its limit short of
 * the tolerance. */
int32_t contact_rs_solve(const contact_rs_model* model, contact_rs_workspace* workspace,
                         const contact_rs_wheel* wheels, size_t wheel_count,
                         contact_rs_patch* patches, size_t patch_capacity, size_t* patch_counts,
                         char* error, size_t error_capacity);

#ifdef __cplusplus
}
#endif

#endif

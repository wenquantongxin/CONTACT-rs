/* C interface of CONTACT-rs: one wheel on its rail, placed by profile markers.
 *
 * SI units throughout. Vectors and rotation matrices are components in the caller's track frame:
 * x forward, y to the right, z down. A rotation matrix takes local components into the track
 * frame and is stored by columns. Velocities are those of the motion relative to inertial space.
 * The rail stands still.
 *
 * A model is immutable and may be shared by threads. Each thread brings a workspace of its own,
 * and workspaces may share the normal solutions they find. Solved on the host, the same input
 * gives the same output to the last bit in any workspace.
 *
 * A device solves the patches of many wheels in batches. Host and device solves use different
 * numerical methods. Their results need not agree bit for bit. Use the same method at both ends
 * of a finite difference. */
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
typedef struct contact_rs_normal_cache contact_rs_normal_cache;
typedef struct contact_rs_workspace contact_rs_workspace;
typedef struct contact_rs_device contact_rs_device;

typedef struct contact_rs_settings {
    /* Distance of the wheel profile's origin from the axle, m. */
    double nominal_radius;
    /* Both bodies, Pa. */
    double youngs_modulus;
    double poisson_ratio;
    /* Constant, or that at no sliding where the model is created with a patch friction law. */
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

/* What a solve tells of one loaded patch beyond its load. */
typedef struct contact_rs_observation {
    /* Largest normal pressure, Pa. */
    double peak_pressure;
    /* Regions of positive pressure: its elements joined along edges and corners. */
    size_t pressure_regions;
    /* Elements in contact, and those among them that slip. */
    size_t contact_elements;
    size_t slip_elements;
} contact_rs_observation;

/* The fields of one loaded patch on its grid, in the contact frame of the patch. Element (ix, iy)
 * has index ix + counts[0] * iy and its centre at first + (ix * step[0], iy * step[1]), with the
 * steps of the patch. The force of the rail on the wheel over an element is
 * (traction_x, traction_y, -pressure) times the area of the element. The arrays are valid only
 * while the sink is called. */
typedef struct contact_rs_field {
    /* The wheel of the call, and which of its loaded patches. */
    size_t wheel;
    size_t patch;
    /* Elements along x and along y. */
    size_t counts[2];
    /* Centre of element (0, 0), m. */
    double first[2];
    /* Normal pressure, Pa. */
    const double* pressure;
    /* Tangential tractions on the wheel, Pa. */
    const double* traction_x;
    const double* traction_y;
    /* 0 outside the contact, 1 in adhesion, 2 in slip. */
    const unsigned char* state;
} contact_rs_field;

typedef void (*contact_rs_field_sink)(void* user, const contact_rs_field* field);

/* The profiles are right-side views, y to the outside of the track and z down, as point_count
 * pairs (y, z) in metres, in either order. Returns NULL on failure.
 *
 * A failing call writes its reason, cut to fit and null-terminated, into `error` when
 * `error_capacity` is not zero. */
contact_rs_model* contact_rs_model_create(const contact_rs_settings* settings,
                                          const double* rail_points, size_t rail_point_count,
                                          const double* wheel_points, size_t wheel_point_count,
                                          char* error, size_t error_capacity);
/* The same model with a friction coefficient that falls with the sliding speed, one for each
 * patch that is solved and the same over all its elements:
 *
 *     mu = friction_coefficient * ((1 - limiting_fraction) * exp(-decay_seconds_per_meter * w)
 *                                  + limiting_fraction),
 *
 * where w, in m/s, is the speed of the patch times the length of its longitudinal and lateral
 * creepages. The spin creepage does not enter, and w is zero for a wheel that stands.
 * `limiting_fraction` lies in 0 to 1 and `decay_seconds_per_meter`, in s/m, is not negative.
 * As with constant friction, friction_coefficient and then mu are raised to 1e-6 where they are
 * less. A fraction of 1 or a decay of zero gives the constant friction of
 * contact_rs_model_create. */
contact_rs_model* contact_rs_model_create_with_exponential_patch_friction(
    const contact_rs_settings* settings, double limiting_fraction, double decay_seconds_per_meter,
    const double* rail_points, size_t rail_point_count, const double* wheel_points,
    size_t wheel_point_count, char* error, size_t error_capacity);
void contact_rs_model_destroy(contact_rs_model* model);

/* Converged normal solutions for workspaces to share: the `capacity` used last by any of them,
 * and none where it is zero. One is used again where the normal problem of a patch is the same
 * to the last bit. The tangential problem is solved anew. */
contact_rs_normal_cache* contact_rs_normal_cache_create(size_t capacity);
void contact_rs_normal_cache_destroy(contact_rs_normal_cache* cache);

/* A workspace keeps the operators of the grids it used last, and normal solutions. The first
 * keeps two grids and, for each, the normal solution it found last. The second keeps
 * `grid_capacity` grids, one where that is zero, and its normal solutions in `cache` in place of
 * its own. It is given a cache that has not been destroyed, which may be destroyed once the
 * workspace is made. Workspaces of different threads may share a cache. */
contact_rs_workspace* contact_rs_workspace_create(void);
contact_rs_workspace* contact_rs_workspace_create_sharing(size_t grid_capacity,
                                                          const contact_rs_normal_cache* cache);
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

/* As contact_rs_solve, and writes beside the load of each loaded patch its observation, at the
 * same index of `observations`.
 *
 * For each wheel whose byte in `fields_wanted` is not zero, `sink` is called with `user` once for
 * each of its loaded patches, in their order, before the call returns. `fields_wanted` and `sink`
 * may be NULL for no fields. The sink must not unwind through this call. When the call fails,
 * fields it has given are not to be used either. */
int32_t contact_rs_solve_observed(const contact_rs_model* model, contact_rs_workspace* workspace,
                                  const contact_rs_wheel* wheels, size_t wheel_count,
                                  contact_rs_patch* patches, contact_rs_observation* observations,
                                  size_t patch_capacity, size_t* patch_counts,
                                  const unsigned char* fields_wanted, contact_rs_field_sink sink,
                                  void* user, char* error, size_t error_capacity);

/* A device that solves the normal and tangential problems of patches in batches: the CUDA
 * device current to the calling thread. It keeps its storage, its FFT plans and the spectra of
 * the elastic kernels from call to call, and starts every solve cold. The thread that creates a
 * device uses it and destroys it, with the same CUDA device and context throughout. Returns
 * NULL on failure, as it always does in a library built without CUDA. */
contact_rs_device* contact_rs_device_create(char* error, size_t error_capacity);
void contact_rs_device_destroy(contact_rs_device* device);

/* As contact_rs_solve, with the wheels solved together: wheel i in workspaces[i], of
 * `wheel_count` workspaces that differ and that no other call uses meanwhile. The normal and
 * tangential problems of the patches go to the device in batches, and those out of the reach of
 * its kernels are solved on the host. Where the steady rolling iteration of the device stalls, its
 * line search fails or it meets a value that is not finite, the host solves that tangential
 * problem with SteadyGS from zero tractions, keeping the existing normal pressure and contact set.
 * The call runs a thread for each wheel.
 *
 * Each patch selects its FFT dimensions independently of the other wheels in the batch. Bitwise
 * agreement across batch compositions is checked on the supported GPU and cuFFT configuration. */
int32_t contact_rs_solve_on_device(const contact_rs_model* model, contact_rs_device* device,
                                   contact_rs_workspace* const* workspaces,
                                   const contact_rs_wheel* wheels, size_t wheel_count,
                                   contact_rs_patch* patches, size_t patch_capacity,
                                   size_t* patch_counts, char* error, size_t error_capacity);

/* As contact_rs_solve_observed and contact_rs_solve_on_device. The sink is called from the
 * calling thread once every wheel is solved, wheel by wheel and patch by patch. */
int32_t contact_rs_solve_observed_on_device(const contact_rs_model* model,
                                            contact_rs_device* device,
                                            contact_rs_workspace* const* workspaces,
                                            const contact_rs_wheel* wheels, size_t wheel_count,
                                            contact_rs_patch* patches,
                                            contact_rs_observation* observations,
                                            size_t patch_capacity, size_t* patch_counts,
                                            const unsigned char* fields_wanted,
                                            contact_rs_field_sink sink, void* user, char* error,
                                            size_t error_capacity);

/* A record of solve calls in a text file, for solving them again elsewhere: what the model was
 * created from, and each call with its wheels and the work it took. `path` names the file, which
 * is replaced where it exists. The model's arguments are those of
 * contact_rs_model_create_with_exponential_patch_friction. `grid_capacity`,
 * `normal_solution_capacity` and `loads_on_device`, not zero where the loads go to a device, tell
 * how the calls were solved. Returns NULL on failure. */
typedef struct contact_rs_record contact_rs_record;
contact_rs_record* contact_rs_record_create(
    const char* path, const contact_rs_settings* settings, double limiting_fraction,
    double decay_seconds_per_meter, const double* rail_points, size_t rail_point_count,
    const double* wheel_points, size_t wheel_point_count, size_t grid_capacity,
    size_t normal_solution_capacity, int32_t loads_on_device, char* error,
    size_t error_capacity);

/* Sets the counts of work of the workspaces, and of the device where it is not NULL, to zero.
 * Called before a solve call that is to be recorded, with what that call will use. */
void contact_rs_work_clear(contact_rs_workspace* const* workspaces, size_t workspace_count,
                           contact_rs_device* device);

/* Appends a call to the record: `kind`, one word of the caller's choice, the wheels that were
 * solved, and the work counted in the workspaces and the device since contact_rs_work_clear.
 * `device` is the one the wheels were solved on in batches, or NULL for a call on the host. With
 * no workspace and no device, the entry holds the inputs only. Threads may append to one record at
 * the same time. Returns 0 on success. */
int32_t contact_rs_record_append(const contact_rs_record* record, const char* kind,
                                 const contact_rs_wheel* wheels, size_t wheel_count,
                                 contact_rs_workspace* const* workspaces, size_t workspace_count,
                                 const contact_rs_device* device, char* error,
                                 size_t error_capacity);

/* Writes what is left to write, closes the file and frees the record, also where it fails.
 * Returns 0 on success. */
int32_t contact_rs_record_finish(contact_rs_record* record, char* error, size_t error_capacity);

#ifdef __cplusplus
}
#endif

#endif

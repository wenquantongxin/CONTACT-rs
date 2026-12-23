/* One wheel on its rail through the C interface of CONTACT-rs.
 *
 * A wheel with a cylindrical tread is pressed onto a rail whose head is as round as the wheel, and
 * rolls freely: the patch is the circle of Hertz. It is solved in a workspace of its own and in
 * one that shares its normal solutions. `make installcheck` builds this on an installed header
 * and library and runs it.
 *
 * Called with `device`, it then solves this wheel and one that creeps together on the device and
 * holds them against the host, as `make installcheck CUDA=1` does. */
#include <contact_rs.h>

#include <math.h>
#include <stdio.h>
#include <string.h>

enum { POINT_COUNT = 121, PATCH_CAPACITY = 4 };

static const double radius = 0.3, approach = 1.0e-4, speed = 20.0;

static int fail(const char* what, const char* reason) {
    fprintf(stderr, "%s: %s\n", what, reason);
    return 1;
}

/* What the patch of the wheel that rolls freely must show. */
static int rolls_freely(const contact_rs_patch* patch, const contact_rs_settings* settings) {
    /* Hertz for two cylinders of one radius at right angles, which is a sphere on a plane. */
    const double modulus = settings->youngs_modulus /
                           (2.0 * (1.0 - settings->poisson_ratio * settings->poisson_ratio));
    const double hertz_load = 4.0 / 3.0 * modulus * sqrt(radius) * pow(approach, 1.5);
    const double load = -patch->force[2];
    printf("the rail bears %.1f N of the wheel, Hertz %.1f N\n", load, hertz_load);
    if (fabs(load - hertz_load) > 0.01 * hertz_load) {
        return fail("force", "the load is not Hertz's to one in a hundred");
    }
    if (hypot(patch->force[0], patch->force[1]) > 1.0e-6 * load) {
        return fail("force", "a wheel that rolls freely is pulled along the rail");
    }
    if (hypot(hypot(patch->point[0], patch->point[1]), patch->point[2]) > 1.0e-6) {
        return fail("point", "the patch is not on the crown of the rail");
    }
    if (patch->rotation[8] < 1.0 - 1.0e-9) {
        return fail("rotation", "the contact frame's z does not point down");
    }
    if (fabs(patch->speed - speed) > 1.0e-9 * speed) {
        return fail("speed", "the creepages do not refer to the speed of the wheel");
    }
    if (patch->step[0] != settings->longitudinal_step ||
        patch->step[1] != settings->lateral_step) {
        return fail("step", "the patch was not solved with the steps of the settings");
    }
    return 0;
}

/* The wheel that rolls freely and one that creeps, solved together on the device. The first
 * bears what it bears on the host, the second is pulled as on the host to one in ten thousand of
 * its load, and observing changes no patch. */
static int on_device(const contact_rs_model* model, const contact_rs_wheel* rolling,
                     const contact_rs_patch* rolling_on_host) {
    char reason[256];
    contact_rs_device* device = contact_rs_device_create(reason, sizeof reason);
    if (device == NULL) {
        return fail("device", reason);
    }
    /* The second wheel turns a thousandth slower than it rolls and drifts as much to the right. */
    contact_rs_wheel wheels[2] = {*rolling, *rolling};
    wheels[1].wheel_angular_velocity[1] *= 0.999;
    wheels[1].wheel_velocity[1] = 0.001 * speed;
    contact_rs_workspace* workspaces[2] = {contact_rs_workspace_create(),
                                           contact_rs_workspace_create()};
    contact_rs_patch patches[2][PATCH_CAPACITY], observed[2][PATCH_CAPACITY];
    contact_rs_patch creeping_on_host[PATCH_CAPACITY];
    contact_rs_observation observations[2][PATCH_CAPACITY];
    size_t counts[2], observed_counts[2], host_count;
    const int failed =
        contact_rs_solve_on_device(model, device, workspaces, wheels, 2, patches[0],
                                   PATCH_CAPACITY, counts, reason, sizeof reason) ||
        contact_rs_solve_observed_on_device(model, device, workspaces, wheels, 2, observed[0],
                                            observations[0], PATCH_CAPACITY, observed_counts,
                                            NULL, NULL, NULL, reason, sizeof reason) ||
        contact_rs_solve(model, workspaces[0], &wheels[1], 1, creeping_on_host, PATCH_CAPACITY,
                         &host_count, reason, sizeof reason);
    contact_rs_workspace_destroy(workspaces[0]);
    contact_rs_workspace_destroy(workspaces[1]);
    contact_rs_device_destroy(device);
    if (failed) {
        return fail("device", reason);
    }
    if (counts[0] != 1 || counts[1] != 1 || observed_counts[0] != 1 || observed_counts[1] != 1 ||
        host_count != 1) {
        return fail("device", "a wheel does not bear on one patch");
    }
    for (int i = 0; i < 2; ++i) {
        if (memcmp(&patches[i][0], &observed[i][0], sizeof patches[i][0]) != 0) {
            return fail("device", "observing changes a patch");
        }
    }
    const double load = -rolling_on_host->force[2];
    if (fabs(patches[0][0].force[2] - rolling_on_host->force[2]) > 1.0e-9 * load) {
        return fail("device", "the wheel that rolls freely does not bear what it bears on the host");
    }
    const double* pull = patches[1][0].force;
    const double* host = creeping_on_host[0].force;
    printf("the rail pulls the creeping wheel with %.1f N on the device, %.1f N on the host\n",
           hypot(pull[0], pull[1]), hypot(host[0], host[1]));
    if (hypot(host[0], host[1]) < 0.01 * load) {
        return fail("device", "the creeping wheel is not pulled");
    }
    if (hypot(hypot(pull[0] - host[0], pull[1] - host[1]), pull[2] - host[2]) > 1.0e-4 * load) {
        return fail("device", "the creeping wheel is not pulled as on the host");
    }
    return 0;
}

int main(int argc, char** argv) {
    const contact_rs_settings settings = {
        .nominal_radius = radius,
        .youngs_modulus = 210.0e9,
        .poisson_ratio = 0.28,
        .friction_coefficient = 0.3,
        .longitudinal_step = 5.0e-4,
        .lateral_step = 5.0e-4,
        .tolerance = 1.0e-5,
        .inner_iteration_limit = 999,
        .outer_iteration_limit = 100,
        .element_limit = 20000,
    };
    /* Right-side views as pairs (y, z), z down: the head of the rail about its crown, and the
     * tread. */
    double rail[2 * POINT_COUNT], wheel[2 * POINT_COUNT];
    for (int i = 0; i < POINT_COUNT; ++i) {
        const double y = 5.0e-4 * (i - POINT_COUNT / 2);
        rail[2 * i] = wheel[2 * i] = y;
        rail[2 * i + 1] = radius - sqrt(radius * radius - y * y);
        wheel[2 * i + 1] = 0.0;
    }
    char reason[256];
    contact_rs_model* model = contact_rs_model_create(&settings, rail, POINT_COUNT, wheel,
                                                      POINT_COUNT, reason, sizeof reason);
    if (model == NULL) {
        return fail("model", reason);
    }
    /* Both markers stand along the track frame: the rail's on the crown, the wheel's on the axle
     * above it, lower than the radius by the approach. */
    const contact_rs_wheel task = {
        .side = CONTACT_RS_RIGHT,
        .rail_origin = {0.0, 0.0, 0.0},
        .rail_rotation = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0},
        .wheel_origin = {0.0, 0.0, approach - radius},
        .wheel_rotation = {1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0},
        .wheel_velocity = {speed, 0.0, 0.0},
        .wheel_angular_velocity = {0.0, -speed / radius, 0.0},
    };
    /* A workspace of its own, and one that shares its normal solutions through a cache. The
     * cache may go once the workspace is made. */
    contact_rs_normal_cache* cache = contact_rs_normal_cache_create(16);
    contact_rs_workspace* workspaces[2] = {contact_rs_workspace_create(),
                                           contact_rs_workspace_create_sharing(4, cache)};
    contact_rs_normal_cache_destroy(cache);
    contact_rs_patch patches[2][PATCH_CAPACITY];
    size_t patch_counts[2];
    int failed = 0;
    for (int i = 0; i < 2; ++i) {
        failed = failed || contact_rs_solve(model, workspaces[i], &task, 1, patches[i],
                                            PATCH_CAPACITY, &patch_counts[i], reason,
                                            sizeof reason);
        contact_rs_workspace_destroy(workspaces[i]);
    }
    const contact_rs_patch* patch = &patches[0][0];
    int status;
    if (failed) {
        status = fail("solve", reason);
    } else if (patch_counts[0] != 1 || patch_counts[1] != 1) {
        status = fail("solve", "the wheel does not bear on one patch");
    } else if (memcmp(patch, &patches[1][0], sizeof *patch) != 0) {
        status = fail("solve", "the two workspaces do not agree to the last bit");
    } else {
        status = rolls_freely(patch, &settings);
    }
    if (status == 0 && argc > 1 && strcmp(argv[1], "device") == 0) {
        status = on_device(model, &task, patch);
    }
    contact_rs_model_destroy(model);
    return status;
}

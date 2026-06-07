//! Verlet integration for spring-mass systems.

use crate::mass::MassPoint;

/// Perform Verlet integration on a mass point.
pub fn verlet_step(point: &mut MassPoint, dt: f64, damping: f64) {
    if point.fixed {
        return;
    }

    let dt_sq = dt * dt;
    let inv_m = point.inverse_mass;

    // acceleration = force / mass
    let ax = point.force[0] * inv_m;
    let ay = point.force[1] * inv_m;
    let az = point.force[2] * inv_m;

    // Verlet: x_new = 2*x - x_prev + a*dt²
    // With damping: x_new = x + (1-d)*(x - x_prev) + a*dt²
    let new_x = point.position[0] + (1.0 - damping) * (point.position[0] - point.prev_position[0]) + ax * dt_sq;
    let new_y = point.position[1] + (1.0 - damping) * (point.position[1] - point.prev_position[1]) + ay * dt_sq;
    let new_z = point.position[2] + (1.0 - damping) * (point.position[2] - point.prev_position[2]) + az * dt_sq;

    // Estimate velocity from position change
    point.velocity[0] = (new_x - point.position[0]) / dt;
    point.velocity[1] = (new_y - point.position[1]) / dt;
    point.velocity[2] = (new_z - point.position[2]) / dt;

    point.prev_position = point.position;
    point.position = [new_x, new_y, new_z];
}

/// Perform a full Verlet simulation step on all points.
pub fn verlet_step_all(points: &mut [MassPoint], dt: f64, damping: f64) {
    for point in points.iter_mut() {
        verlet_step(point, dt, damping);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gravity_fall() {
        let mut p = MassPoint::new([0.0, 10.0, 0.0], 1.0);
        p.apply_force([0.0, -9.81, 0.0]);
        verlet_step(&mut p, 0.1, 0.0);
        // Should have fallen slightly
        assert!(p.position[1] < 10.0);
    }

    #[test]
    fn fixed_doesnt_move() {
        let mut p = MassPoint::fixed([0.0, 10.0, 0.0]);
        p.apply_force([0.0, -9.81, 0.0]);
        verlet_step(&mut p, 0.1, 0.0);
        assert_eq!(p.position, [0.0, 10.0, 0.0]);
    }

    #[test]
    fn no_force_stays_put() {
        let mut p = MassPoint::new([5.0, 5.0, 5.0], 1.0);
        verlet_step(&mut p, 0.1, 0.0);
        assert_eq!(p.position, [5.0, 5.0, 5.0]);
    }

    #[test]
    fn velocity_estimated() {
        let mut p = MassPoint::new([0.0, 0.0, 0.0], 1.0);
        p.prev_position = [-1.0, 0.0, 0.0]; // implies velocity of 1/0.1 = 10 in x
        verlet_step(&mut p, 0.1, 0.0);
        // velocity should be estimated from position change
        assert!(p.velocity[0] > 0.0);
    }

    #[test]
    fn damping_reduces_motion() {
        let mut p1 = MassPoint::new([0.0, 0.0, 0.0], 1.0);
        let mut p2 = MassPoint::new([0.0, 0.0, 0.0], 1.0);
        p1.prev_position = [-1.0, 0.0, 0.0];
        p2.prev_position = [-1.0, 0.0, 0.0];

        verlet_step(&mut p1, 0.1, 0.0);
        verlet_step(&mut p2, 0.1, 0.9); // heavy damping

        // p1 should have moved more than p2
        assert!(p1.position[0] > p2.position[0]);
    }

    #[test]
    fn multi_point_step() {
        let mut points = vec![
            MassPoint::new([0.0, 0.0, 0.0], 1.0),
            MassPoint::new([1.0, 0.0, 0.0], 1.0),
        ];
        points[0].apply_force([0.0, -1.0, 0.0]);
        points[1].apply_force([0.0, -1.0, 0.0]);
        verlet_step_all(&mut points, 0.1, 0.0);
        assert!(points[0].position[1] < 0.0);
        assert!(points[1].position[1] < 0.0);
    }
}

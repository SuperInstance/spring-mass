//! Distance constraint for spring-mass systems.

use crate::mass::MassPoint;

/// A distance constraint that maintains a fixed distance between two points.
#[derive(Debug, Clone)]
pub struct DistanceConstraint {
    pub a: usize,
    pub b: usize,
    pub target_distance: f64,
}

impl DistanceConstraint {
    pub fn new(a: usize, b: usize, target_distance: f64) -> Self {
        Self {
            a,
            b,
            target_distance,
        }
    }

    /// Project constraint: move points toward target distance.
    /// Returns the error (current_distance - target_distance).
    pub fn project(&self, points: &mut [MassPoint]) -> f64 {
        let pa = &points[self.a];
        let pb = &points[self.b];

        let dx = pb.position[0] - pa.position[0];
        let dy = pb.position[1] - pa.position[1];
        let dz = pb.position[2] - pa.position[2];
        let dist = (dx * dx + dy * dy + dz * dz).sqrt();

        if dist < 1e-12 {
            return 0.0;
        }

        let error = dist - self.target_distance;
        let total_inv_mass = pa.inverse_mass + pb.inverse_mass;

        if total_inv_mass < 1e-12 {
            return error; // both fixed
        }

        let correction = error / total_inv_mass;
        let nx = dx / dist;
        let ny = dy / dist;
        let nz = dz / dist;

        let wa = pa.inverse_mass * correction;
        let wb = pb.inverse_mass * correction;

        points[self.a].position[0] += wa * nx;
        points[self.a].position[1] += wa * ny;
        points[self.a].position[2] += wa * nz;
        points[self.b].position[0] -= wb * nx;
        points[self.b].position[1] -= wb * ny;
        points[self.b].position[2] -= wb * nz;

        error
    }
}

/// Solve a set of constraints iteratively.
pub fn solve_constraints(
    points: &mut [MassPoint],
    constraints: &[DistanceConstraint],
    iterations: usize,
) -> f64 {
    let mut max_error = 0.0;
    for _ in 0..iterations {
        for constraint in constraints {
            let err = constraint.project(points).abs();
            if err > max_error {
                max_error = err;
            }
        }
    }
    max_error
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn constraint_moves_toward_target() {
        let mut points = vec![
            MassPoint::new([0.0, 0.0, 0.0], 1.0),
            MassPoint::new([2.0, 0.0, 0.0], 1.0),
        ];
        let c = DistanceConstraint::new(0, 1, 1.0);
        let error = c.project(&mut points);
        assert!(error > 0.0);
        let new_dist = points[0].distance_to(&points[1]);
        assert!(new_dist < 2.0);
    }

    #[test]
    fn constraint_converges() {
        let mut points = vec![
            MassPoint::new([0.0, 0.0, 0.0], 1.0),
            MassPoint::new([3.0, 0.0, 0.0], 1.0),
        ];
        let constraints = vec![DistanceConstraint::new(0, 1, 1.0)];
        solve_constraints(&mut points, &constraints, 50);
        let dist = points[0].distance_to(&points[1]);
        assert!((dist - 1.0).abs() < 0.01);
    }

    #[test]
    fn fixed_point_stays() {
        let mut points = vec![
            MassPoint::fixed([0.0, 0.0, 0.0]),
            MassPoint::new([2.0, 0.0, 0.0], 1.0),
        ];
        let c = DistanceConstraint::new(0, 1, 1.0);
        c.project(&mut points);
        assert_eq!(points[0].position, [0.0, 0.0, 0.0]);
        let dist = points[0].distance_to(&points[1]);
        assert!((dist - 1.0).abs() < 0.01);
    }

    #[test]
    fn zero_distance_target() {
        let mut points = vec![
            MassPoint::new([0.0, 0.0, 0.0], 1.0),
            MassPoint::new([1.0, 0.0, 0.0], 1.0),
        ];
        let c = DistanceConstraint::new(0, 1, 0.0);
        let err = c.project(&mut points);
        assert!((err - 1.0).abs() < 0.01);
    }
}

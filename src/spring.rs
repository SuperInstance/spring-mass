//! Spring force computation.

use crate::mass::MassPoint;

/// A spring connecting two mass points.
#[derive(Debug, Clone)]
pub struct Spring {
    pub a: usize, // index of first mass point
    pub b: usize, // index of second mass point
    pub rest_length: f64,
    pub stiffness: f64,
    pub damping: f64,
}

impl Spring {
    pub fn new(a: usize, b: usize, rest_length: f64, stiffness: f64) -> Self {
        Self {
            a,
            b,
            rest_length,
            stiffness,
            damping: 0.0,
        }
    }

    pub fn with_damping(mut self, damping: f64) -> Self {
        self.damping = damping;
        self
    }

    /// Compute spring force and apply to both mass points.
    pub fn apply_forces(&self, points: &mut [MassPoint]) {
        let pa = &points[self.a];
        let pb = &points[self.b];

        let dx = pb.position[0] - pa.position[0];
        let dy = pb.position[1] - pa.position[1];
        let dz = pb.position[2] - pa.position[2];
        let dist = (dx * dx + dy * dy + dz * dz).sqrt();

        if dist < 1e-12 {
            return;
        }

        // Spring force: F = -k * (dist - rest) * direction
        let extension = dist - self.rest_length;
        let spring_force = self.stiffness * extension;

        // Damping force: F = -c * relative_velocity_along_spring
        let dvx = pb.velocity[0] - pa.velocity[0];
        let dvy = pb.velocity[1] - pa.velocity[1];
        let dvz = pb.velocity[2] - pa.velocity[2];
        let relative_vel = (dvx * dx + dvy * dy + dvz * dz) / dist;
        let damping_force = self.damping * relative_vel;

        let total_force = spring_force + damping_force;
        let fx = total_force * dx / dist;
        let fy = total_force * dy / dist;
        let fz = total_force * dz / dist;

        // Apply equal and opposite forces
        points[self.a].apply_force([fx, fy, fz]);
        points[self.b].apply_force([-fx, -fy, -fz]);
    }

    /// Compute current strain (extension / rest_length).
    pub fn strain(&self, points: &[MassPoint]) -> f64 {
        let dist = points[self.a].distance_to(&points[self.b]);
        if self.rest_length > 1e-12 {
            (dist - self.rest_length) / self.rest_length
        } else {
            0.0
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn stretched_spring_pulls() {
        let mut points = vec![
            MassPoint::new([0.0, 0.0, 0.0], 1.0),
            MassPoint::new([2.0, 0.0, 0.0], 1.0),
        ];
        let spring = Spring::new(0, 1, 1.0, 10.0);
        spring.apply_forces(&mut points);

        // Point 0 should be pulled toward 1 (positive x)
        assert!(points[0].force[0] > 0.0);
        // Point 1 should be pulled toward 0 (negative x)
        assert!(points[1].force[0] < 0.0);
    }

    #[test]
    fn compressed_spring_pushes() {
        let mut points = vec![
            MassPoint::new([0.0, 0.0, 0.0], 1.0),
            MassPoint::new([0.5, 0.0, 0.0], 1.0),
        ];
        let spring = Spring::new(0, 1, 1.0, 10.0);
        spring.apply_forces(&mut points);

        // Point 0 should be pushed away from 1 (negative x)
        assert!(points[0].force[0] < 0.0);
    }

    #[test]
    fn rest_length_zero_force() {
        let mut points = vec![
            MassPoint::new([0.0, 0.0, 0.0], 1.0),
            MassPoint::new([1.0, 0.0, 0.0], 1.0),
        ];
        let spring = Spring::new(0, 1, 1.0, 10.0);
        spring.apply_forces(&mut points);
        assert!((points[0].force[0]).abs() < 1e-10);
    }

    #[test]
    fn strain_stretched() {
        let points = vec![
            MassPoint::new([0.0, 0.0, 0.0], 1.0),
            MassPoint::new([2.0, 0.0, 0.0], 1.0),
        ];
        let spring = Spring::new(0, 1, 1.0, 10.0);
        assert!((spring.strain(&points) - 1.0).abs() < 1e-10);
    }

    #[test]
    fn strain_compressed() {
        let points = vec![
            MassPoint::new([0.0, 0.0, 0.0], 1.0),
            MassPoint::new([0.5, 0.0, 0.0], 1.0),
        ];
        let spring = Spring::new(0, 1, 1.0, 10.0);
        assert!((spring.strain(&points) + 0.5).abs() < 1e-10);
    }
}

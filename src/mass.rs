//! Mass point for spring-mass systems.

/// A point mass in 3D space.
#[derive(Debug, Clone)]
pub struct MassPoint {
    pub position: [f64; 3],
    pub prev_position: [f64; 3],
    pub velocity: [f64; 3],
    pub force: [f64; 3],
    pub mass: f64,
    pub inverse_mass: f64,
    pub fixed: bool,
}

impl MassPoint {
    pub fn new(position: [f64; 3], mass: f64) -> Self {
        Self {
            position,
            prev_position: position,
            velocity: [0.0, 0.0, 0.0],
            force: [0.0, 0.0, 0.0],
            mass,
            inverse_mass: if mass > 0.0 { 1.0 / mass } else { 0.0 },
            fixed: false,
        }
    }

    /// Create a fixed (immovable) point.
    pub fn fixed(position: [f64; 3]) -> Self {
        let mut p = Self::new(position, 0.0);
        p.fixed = true;
        p
    }

    /// Apply a force.
    pub fn apply_force(&mut self, f: [f64; 3]) {
        if !self.fixed {
            self.force[0] += f[0];
            self.force[1] += f[1];
            self.force[2] += f[2];
        }
    }

    /// Apply gravity.
    pub fn apply_gravity(&mut self, g: [f64; 3]) {
        if !self.fixed {
            self.force[0] += self.mass * g[0];
            self.force[1] += self.mass * g[1];
            self.force[2] += self.mass * g[2];
        }
    }

    /// Distance to another point.
    pub fn distance_to(&self, other: &MassPoint) -> f64 {
        let dx = self.position[0] - other.position[0];
        let dy = self.position[1] - other.position[1];
        let dz = self.position[2] - other.position[2];
        (dx * dx + dy * dy + dz * dz).sqrt()
    }

    /// Reset force accumulator.
    pub fn clear_force(&mut self) {
        self.force = [0.0, 0.0, 0.0];
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn new_point() {
        let p = MassPoint::new([1.0, 2.0, 3.0], 5.0);
        assert_eq!(p.position, [1.0, 2.0, 3.0]);
        assert!((p.mass - 5.0).abs() < 1e-10);
        assert!((p.inverse_mass - 0.2).abs() < 1e-10);
        assert!(!p.fixed);
    }

    #[test]
    fn fixed_point() {
        let p = MassPoint::fixed([0.0, 0.0, 0.0]);
        assert!(p.fixed);
        assert_eq!(p.inverse_mass, 0.0);
    }

    #[test]
    fn apply_force_free() {
        let mut p = MassPoint::new([0.0, 0.0, 0.0], 1.0);
        p.apply_force([1.0, 2.0, 3.0]);
        assert_eq!(p.force, [1.0, 2.0, 3.0]);
    }

    #[test]
    fn apply_force_fixed_ignored() {
        let mut p = MassPoint::fixed([0.0, 0.0, 0.0]);
        p.apply_force([1.0, 2.0, 3.0]);
        assert_eq!(p.force, [0.0, 0.0, 0.0]);
    }

    #[test]
    fn distance_to() {
        let a = MassPoint::new([0.0, 0.0, 0.0], 1.0);
        let b = MassPoint::new([3.0, 4.0, 0.0], 1.0);
        assert!((a.distance_to(&b) - 5.0).abs() < 1e-10);
    }
}

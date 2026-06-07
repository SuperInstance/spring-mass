//! Cloth simulation using spring-mass system.

use crate::constraint::{DistanceConstraint, solve_constraints};
use crate::mass::MassPoint;
use crate::spring::Spring;
use crate::verlet::verlet_step_all;

/// A cloth grid.
pub struct Cloth {
    pub points: Vec<MassPoint>,
    pub springs: Vec<Spring>,
    pub constraints: Vec<DistanceConstraint>,
    pub width: usize,
    pub height: usize,
    pub spacing: f64,
}

impl Cloth {
    /// Create a cloth grid.
    /// `fixed_top` pins the top row.
    pub fn new(width: usize, height: usize, spacing: f64, stiffness: f64, fixed_top: bool) -> Self {
        let mut points = Vec::with_capacity(width * height);
        let mut springs = Vec::new();
        let mut constraints = Vec::new();

        // Create mass points in a grid
        for j in 0..height {
            for i in 0..width {
                let x = i as f64 * spacing;
                let y = -(j as f64) * spacing;
                let mut p = MassPoint::new([x, y, 0.0], 1.0);
                if fixed_top && j == 0 {
                    p = MassPoint::fixed([x, y, 0.0]);
                }
                points.push(p);
            }
        }

        // Helper to get index
        let idx = |i: usize, j: usize| j * width + i;

        // Structural springs (horizontal and vertical)
        for j in 0..height {
            for i in 0..width {
                // Right neighbor
                if i + 1 < width {
                    let a = idx(i, j);
                    let b = idx(i + 1, j);
                    springs.push(Spring::new(a, b, spacing, stiffness));
                    constraints.push(DistanceConstraint::new(a, b, spacing));
                }
                // Bottom neighbor
                if j + 1 < height {
                    let a = idx(i, j);
                    let b = idx(i, j + 1);
                    springs.push(Spring::new(a, b, spacing, stiffness));
                    constraints.push(DistanceConstraint::new(a, b, spacing));
                }
                // Diagonal (shear) springs
                if i + 1 < width && j + 1 < height {
                    let a = idx(i, j);
                    let b = idx(i + 1, j + 1);
                    let diag = spacing * std::f64::consts::SQRT_2;
                    springs.push(Spring::new(a, b, diag, stiffness * 0.5));
                    constraints.push(DistanceConstraint::new(a, b, diag));
                }
                if i > 0 && j + 1 < height {
                    let a = idx(i, j);
                    let b = idx(i - 1, j + 1);
                    let diag = spacing * std::f64::consts::SQRT_2;
                    springs.push(Spring::new(a, b, diag, stiffness * 0.5));
                    constraints.push(DistanceConstraint::new(a, b, diag));
                }
            }
        }

        Self {
            points,
            springs,
            constraints,
            width,
            height,
            spacing,
        }
    }

    /// Simulate one step.
    pub fn step(&mut self, dt: f64, gravity: [f64; 3], damping: f64, constraint_iterations: usize) {
        // Apply gravity
        for point in &mut self.points {
            point.clear_force();
            point.apply_gravity(gravity);
        }

        // Apply spring forces
        for spring in &self.springs {
            spring.apply_forces(&mut self.points);
        }

        // Verlet integration
        verlet_step_all(&mut self.points, dt, damping);

        // Constraint solving
        solve_constraints(&mut self.points, &self.constraints, constraint_iterations);
    }

    /// Get position of a grid point.
    pub fn get_position(&self, i: usize, j: usize) -> [f64; 3] {
        self.points[j * self.width + i].position
    }

    /// Total number of points.
    pub fn point_count(&self) -> usize {
        self.points.len()
    }

    /// Number of springs.
    pub fn spring_count(&self) -> usize {
        self.springs.len()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cloth_creation() {
        let cloth = Cloth::new(5, 5, 1.0, 100.0, false);
        assert_eq!(cloth.point_count(), 25);
        assert!(cloth.spring_count() > 0);
    }

    #[test]
    fn top_row_fixed() {
        let cloth = Cloth::new(3, 3, 1.0, 100.0, true);
        assert!(cloth.points[0].fixed);
        assert!(cloth.points[1].fixed);
        assert!(cloth.points[2].fixed);
        assert!(!cloth.points[3].fixed);
    }

    #[test]
    fn cloth_falls_under_gravity() {
        let mut cloth = Cloth::new(3, 3, 1.0, 100.0, false);
        let initial_y = cloth.points[4].position[1]; // center point
        cloth.step(0.01, [0.0, -9.81, 0.0], 0.01, 5);
        // Should have fallen
        assert!(cloth.points[4].position[1] < initial_y);
    }

    #[test]
    fn fixed_top_doesnt_fall() {
        let mut cloth = Cloth::new(3, 3, 1.0, 100.0, true);
        let initial_top_y = cloth.points[0].position[1];
        cloth.step(0.01, [0.0, -9.81, 0.0], 0.01, 5);
        assert!((cloth.points[0].position[1] - initial_top_y).abs() < 1e-10);
    }

    #[test]
    fn get_position() {
        let cloth = Cloth::new(3, 3, 1.0, 100.0, false);
        let pos = cloth.get_position(2, 1);
        assert!((pos[0] - 2.0).abs() < 1e-10);
        assert!((pos[1] + 1.0).abs() < 1e-10);
    }

    #[test]
    fn structural_springs_count() {
        let cloth = Cloth::new(3, 3, 1.0, 100.0, false);
        // Structural: 3*2 horizontal + 2*3 vertical = 12
        // Diagonal: 2*2 + 2*2 = 8
        // Total = 20
        assert_eq!(cloth.spring_count(), 20);
    }
}

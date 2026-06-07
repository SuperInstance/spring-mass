# spring-mass

Spring-mass system with constraint solving, Verlet integration, and cloth simulation in pure Rust.

## Features

- **Mass points** — Fixed and free mass points in 3D with force accumulation
- **Springs** — Hooke's law springs with damping
- **Constraints** — Distance constraints with iterative solving
- **Verlet integration** — Stable position-based integration with damping
- **Cloth simulation** — Grid-based cloth with structural and shear springs
- **Zero dependencies** — Pure `std` implementation

## Modules

| Module | Description |
|--------|-------------|
| `mass` | Mass point data structure |
| `spring` | Spring force computation |
| `constraint` | Distance constraint solving |
| `verlet` | Verlet integration |
| `cloth` | Cloth simulation grid |

## Quick Start

```rust
use spring_mass::cloth::Cloth;

let mut cloth = Cloth::new(10, 10, 0.1, 500.0, true);

for _ in 0..100 {
    cloth.step(0.016, [0.0, -9.81, 0.0], 0.01, 10);
}

println!("Bottom center: {:?}", cloth.get_position(5, 9));
```

## License

MIT OR Apache-2.0

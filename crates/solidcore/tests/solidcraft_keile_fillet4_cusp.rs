//! Not upstream (`fixes.edgeuse_cusp_convexity`): a round on a knife edge, where a plane runs
//! tangentially into a cylinder from outside it (interior angle 0).
//!
//! SolidCraft's Keile Body3 before its Fillet4 (`data/solidcraft_keile_before_fillet4.smb`): a
//! 10 mm thick wedge, bounded by the plane `l13`, tangent to the cylinder `c1` (r 11, axis along
//! x through y -11, z -45.8) at y -21.438, z -49.271, the cylinder (material outside it), its R1
//! round to the plane `l3` (z -34.8), and `l3`. R0.3 on the knife edge: the ball touches the
//! plane and the cylinder from outside, s = 2 sqrt(11 * 0.3) from the edge along the plane; off,
//! s (11.3)/2 - 11^2 t/2 - 0.3^2 (pi - t)/2 = 0.597079 mm2 (t = acos(10.7/11.3)) over 10 mm:
//! 502.07311 - 5.97079 = 496.10232 mm3, 7 faces. Without the fix the Nx1 corners took the edge
//! for concave, the side faces' tips stayed and the result was not orientable (1005).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)] // test helpers

use solidcore::blend::fillet_executive::api::fillet_edges;
use solidcore::geom::attribute::AttributeStore;
use solidcore::kernel::{Kernel, UpstreamFixes};
use solidcore::mass::integrator::properties::brep_volume_default;
use solidcore::math::Point3;
use solidcore::query::api_queries::edge_closest_point;
use solidcore::topology::api_files::read_brep_from_file;
use solidcore::topology::brep::p10::TopologyEnv;
use solidcore::topology::brep::validation::{check_brep, CheckLevel};
use solidcore::topology::topology::NotifyRecords;
use solidcore::topology::{loopuse, EdgeId};
use solidcore::Brep;

const INPUT: &[u8] = include_bytes!("data/solidcraft_keile_before_fillet4.smb");

/// Fillet4's pick: the middle of the cusp edge.
const EDGE: [f64; 3] = [0.0, -21.438041364680977, -49.27092098285297];

/// A SolidCraft file, read under the notification naming as SolidCraft reads it.
fn read(k: &mut Kernel, bytes: &[u8]) -> Brep {
    let mut attributes = AttributeStore::default();
    let mut records = NotifyRecords::new();
    let mut env = TopologyEnv {
        all_attributes: &[],
        attributes: &mut attributes,
        key_of: &loopuse::notify_ref,
        records: &mut records,
        next_key: 1 << 50,
    };
    let mut b = read_brep_from_file(k, Some(bytes.to_vec()), false, false, &mut env).unwrap();
    b.refresh_cached_topology();
    b
}

/// The edge nearest `p`, within 0.01.
fn pick(k: &Kernel, b: &Brep, p: [f64; 3]) -> EdgeId {
    let q = Point3::new(p[0], p[1], p[2]);
    let mut best = (0.01, None);
    for &e in b.edge_list() {
        if let Ok(c) = edge_closest_point(k, b, e, q) {
            if c.closest.distance <= best.0 {
                best = (c.closest.distance, Some(e));
            }
        }
    }
    best.1.unwrap_or_else(|| panic!("no edge near {p:?}"))
}

#[test]
fn keile_fillet4_rounds_the_cusp() {
    let mut k = Kernel {
        fixes: UpstreamFixes::all(),
        ..Kernel::default()
    };
    let mut b = read(&mut k, INPUT);
    assert_eq!(b.face_list().len(), 6);
    let before = brep_volume_default(&k, &mut b, 1e-6).unwrap();
    assert!((before - 502.07311).abs() < 1e-4, "{before}");
    let e = pick(&k, &b, EDGE);
    fillet_edges(&mut k, &mut b, &[e], 0.3, 1, 1, 0.0).unwrap();
    assert_eq!(b.face_list().len(), 7);
    let after = brep_volume_default(&k, &mut b, 1e-6).unwrap();
    assert!((after - 496.10232).abs() < 1e-4, "{after}");
    let lines = check_brep(&mut k, &mut b, CheckLevel::Level2)
        .unwrap()
        .lines();
    assert!(lines.is_empty(), "{lines:?}");
}

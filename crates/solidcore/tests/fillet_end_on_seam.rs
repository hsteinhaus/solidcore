//! A round whose end vertex is also the end of a periodic face's seam edge.
//!
//! SolidCraft's Pixracer_Basis before Fillet2 (`data/pixracer_basis_at39.smb`, Fusion's state
//! as SolidCraft reads its STEP): the four top edges of the frame's walls (x, y = ±35, z = 36.8)
//! each run between two vertical corner cylinders (r 7). At both ends of the x = −35 edge the
//! corner cylinder's seam edge comes down into the edge's end vertex; at the other three edges
//! the seams lie elsewhere. Fillet2 rounds the four edges r 1.5. Fusion builds all four alike,
//! the seam edge shortened to the round's rail end (at40: 104 faces, 15251.185 mm³); the round
//! along x = −35 failed (SMLib 1001), its three twins built.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use solidcore::blend::fillet_executive::api::fillet_edges;
use solidcore::geom::attribute::{AttributeStore, ObjectKey};
use solidcore::geom::object::ObjectRef;
use solidcore::kernel::UpstreamFixes;
use solidcore::mass::integrator::properties::{brep_volume, PropertyAttributes};
use solidcore::math::Point3;
use solidcore::topology::api_files::read_brep_from_file;
use solidcore::topology::brep::validation::{check_brep, CheckLevel};
use solidcore::topology::brep::{p1, p10::TopologyEnv};
use solidcore::topology::topology::NotifyRecords;
use solidcore::topology::{edge, Brep, EdgeId};
use solidcore::{EntityRef, Kernel};

const BODY: &[u8] = include_bytes!("data/pixracer_basis_at39.smb");

fn body(k: &mut Kernel) -> Brep {
    let key = |_: EntityRef| ObjectRef {
        key: ObjectKey(0),
        type_code: 0,
    };
    let mut attributes = AttributeStore::default();
    let mut records = NotifyRecords::new();
    let mut env = TopologyEnv {
        all_attributes: &[],
        attributes: &mut attributes,
        key_of: &key,
        records: &mut records,
        next_key: 1 << 40,
    };
    let mut b = read_brep_from_file(k, Some(BODY.to_vec()), false, false, &mut env).unwrap();
    b.use_arena_naming().unwrap();
    b.refresh_cached_topology();
    b
}

/// The edge of `b` through `p` (its curve passes within 1e-9 of it inside its interval).
fn edge_through(k: &Kernel, b: &Brep, p: Point3) -> EdgeId {
    let found: Vec<EdgeId> = p1::edges(b, None)
        .unwrap()
        .into_iter()
        .filter(|&e| {
            let c = edge::curve(b, e).unwrap().unwrap();
            let ivl = edge::interval(b, e).unwrap();
            let a = c.evaluate_point(k, ivl.min()).unwrap();
            let z = c.evaluate_point(k, ivl.max()).unwrap();
            // straight edges: p on the segment
            let t = (p - a).dot(z - a) / (z - a).dot(z - a);
            (0.0..=1.0).contains(&t) && (a + (z - a) * t).distance(p) < 1e-9
        })
        .collect();
    assert_eq!(found.len(), 1, "{p:?}");
    found[0]
}

#[test]
fn fillet2_rounds_the_wall_whose_ends_carry_seams() {
    let mut k = Kernel::default();
    k.fixes = UpstreamFixes::all();
    let mut b = body(&mut k);
    let edges: Vec<EdgeId> = [
        [0.0, 35.0, 36.8],
        [-35.0, 0.0, 36.8],
        [0.0, -35.0, 36.8],
        [35.0, 0.0, 36.8],
    ]
    .iter()
    .map(|p| edge_through(&k, &b, Point3::new(p[0], p[1], p[2])))
    .collect();
    fillet_edges(&mut k, &mut b, &edges, 1.5, 1, 1, 1.0).unwrap();
    let check = check_brep(&mut k, &mut b, CheckLevel::Level2).unwrap();
    assert!(check.is_valid(), "{:?}", check.lines());
    assert_eq!(p1::faces(&b, None).unwrap().len(), 104);
    let store = AttributeStore::new();
    let key_of = |_| ObjectKey(0);
    let attrs = PropertyAttributes {
        store: &store,
        key_of: &key_of,
    };
    let v = brep_volume(&k, &mut b, 1e-7, &attrs).unwrap();
    assert!((v - 15251.185).abs() < 1e-3, "{v}");
}

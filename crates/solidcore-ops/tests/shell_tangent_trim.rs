//! A shell's rim edge that ends on the edge between two tangent faces ends on that edge.
//!
//! SolidCraft's Pixracer_Basis: Body34 (`data/pixracer_basis_body34.json.gz`, the body as
//! SolidCraft hands it to Shell1) is a frame whose side planes x = ±35 and y = ±35 run
//! tangentially into vertical r 7 corner cylinders, along the lines (±35, ±28, z) and
//! (±28, ±35, z), under an arch cut along the diagonals. Shell1 opens the sides, the corners
//! and the top and shells 1.2 inward: the arch's offset (r 12.7) crosses each tangency line at
//! z = 11.1957257149781. The vertex there lay 2.1e-7 off the line (the crossing taken from the
//! two edges' UV curves, between tangent faces), and joining the frame to the wall it stands
//! on left an edge near, not on, the wall's seam (SMLib's check: Face Near missing Seam).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::io::Read;

use solidcore_ops::{offset, session, Body};
use solidcore_record::brep::Brep as Record;

#[test]
fn the_rim_ends_on_the_tangency_edge() {
    session::set_fixes(solidcore::kernel::UpstreamFixes::NAMES.iter().copied()).unwrap();
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data/pixracer_basis_body34.json.gz");
    let mut text = String::new();
    flate2::read::GzDecoder::new(std::fs::File::open(path).unwrap())
        .read_to_string(&mut text)
        .unwrap();
    let record: Record = serde_json::from_str(&text).unwrap();
    let (body, order) = Body::from_record(&record, true).unwrap();
    // Shell1's open faces: the four sides, the four corners and the top, by record index
    let open = [13, 2, 7, 12, 1, 11, 8, 9, 10, 0];
    offset::shell(&body, &order, &open, -1.2).unwrap();
    let (out, _) = body.to_record().unwrap();
    let mut crossings = 0;
    for v in &out.vertices {
        let [x, y, z] = v.point;
        if !(10.0..12.5).contains(&z) {
            continue;
        }
        for (a, b) in [(x, y), (y, x)] {
            let off = (a.abs() - 35.0).hypot(b.abs() - 28.0);
            if off < 1e-3 {
                crossings += 1;
                assert!(off < 1e-9, "{:?} is {off:e} off its tangency line", v.point);
            }
        }
    }
    assert!(crossings >= 4, "{crossings} crossings");
}

//! The UV trim curve of an exact conic on a surface of revolution is the conic.
//!
//! SolidCraft's Pixracer_Basis Shell1 (Body34, `solidcore-ops/tests/data`): the side plane x = 35
//! cuts the shell's arch, a cylinder of r 12.7 about a horizontal diagonal, in an ellipse; the
//! shell makes that rim edge the exact ellipse (`MakeEdgesOnAnalyticsExact`) and drops it onto
//! both faces for their UV trim curves. On the cylinder the fitted UV curve strayed 1.65e-5 from
//! the ellipse, and the edge's tolerance was raised to twice that, on exact geometry.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::io::Read;

use solidcore::curve::curve::CurveKind;
use solidcore::kernel::{Kernel, UpstreamFixes};
use solidcore::math::Point2;
use solidcore::offset::offset_executive::p2::{shell_brep_simple, OffsetOptions, ShellOptions};
use solidcore::topology::brep::p1;
use solidcore::topology::{edge, edgeuse, face, vertex, FaceId};
use solidcore_convert::brep::to_kernel;
use solidcore_record::brep::Brep as Record;

#[test]
fn a_rim_ellipse_on_the_arch_has_its_own_uv_curve() {
    let mut k = Kernel::default();
    k.fixes = UpstreamFixes::all();
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../solidcore-ops/tests/data/pixracer_basis_body34.json.gz");
    let mut text = String::new();
    flate2::read::GzDecoder::new(std::fs::File::open(path).unwrap())
        .read_to_string(&mut text)
        .unwrap();
    let record: Record = serde_json::from_str(&text).unwrap();
    let input_tol = record.edges.iter().map(|e| e.tolerance).fold(0.0, f64::max);
    let (b, order) = to_kernel(&mut k, &record, true).unwrap();
    // Shell1's open faces: the four sides, the four corners and the top, by record index
    let open: Vec<FaceId> = [13, 2, 7, 12, 1, 11, 8, 9, 10, 0]
        .iter()
        .map(|&i| order.faces[i])
        .collect();
    let options = ShellOptions {
        offset: OffsetOptions {
            distance: -1.2,
            extend_convex_edges: true,
            merge_results: true,
        },
        create_offset_solid: true,
        merge_sheet_side_walls: true,
    };
    let r = shell_brep_simple(&mut k, &b, options, &open).unwrap();
    let corner = |e| {
        [
            edge::start_vertex(&r, e).unwrap(),
            edge::end_vertex(&r, e).unwrap(),
        ]
        .iter()
        .flatten()
        .any(|&v| {
            let p = vertex::point(&r, v).unwrap();
            (10.0..12.5).contains(&p.z)
                && ((p.x.abs() - 35.0).hypot(p.y.abs() - 28.0) < 1e-3
                    || (p.y.abs() - 35.0).hypot(p.x.abs() - 28.0) < 1e-3)
        })
    };
    let mut ellipses = 0;
    for e in p1::edges(&r, None).unwrap() {
        let curve = edge::curve(&r, e).unwrap().unwrap();
        if !matches!(curve.kind(), CurveKind::Ellipse(_)) || !corner(e) {
            continue;
        }
        ellipses += 1;
        let ivl = edge::interval(&r, e).unwrap();
        for &eu in &r.edge(e).unwrap().edgeuses {
            let uv = edgeuse::p1::uv_trim_curve(&r, eu)
                .unwrap()
                .0
                .expect("a UV trim curve");
            let f = edgeuse::p1::face(&r, eu).unwrap().unwrap();
            let surface = face::p2::surface(&r, f).unwrap().unwrap();
            let mut most = 0.0f64;
            for i in 0..=64 {
                let t = ivl.min() + ivl.length() * f64::from(i) / 64.0;
                let q = uv.evaluate_point(&k, t).unwrap();
                let on = surface.evaluate_point(&k, Point2::new(q.x, q.y)).unwrap();
                most = most.max(on.distance(curve.evaluate_point(&k, t).unwrap()));
            }
            assert!(
                most < 1e-9,
                "{e:?} on {f:?}: its UV curve strays {most:e} from it"
            );
        }
        let tol = edge::tolerance(&r, e).unwrap();
        assert!(
            tol <= input_tol,
            "{e:?}'s tolerance grew to {tol:e} (the body's edges: {input_tol:e})"
        );
    }
    assert!(ellipses >= 4, "{ellipses} rim ellipses");
}

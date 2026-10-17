//! Every input of `examples/` runs: shortened to 100 production and 20
//! equilibration cycles, each sampling frequency capped at 50 so every
//! sampler samples, the running energy exact at the end (see [`run`]).

use super::*;

/// `value` with every `Frequency` and `PrintFrequency` capped at
/// `limit`.
fn cap_frequencies(value: &mut Value, limit: u64) {
    match value {
        Value::Object(map) => {
            for (key, v) in map.iter_mut() {
                if (key == "Frequency" || key == "PrintFrequency")
                    && v.as_u64().is_some_and(|f| f > limit)
                {
                    *v = json!(limit);
                } else {
                    cap_frequencies(v, limit);
                }
            }
        }
        Value::Array(items) => items.iter_mut().for_each(|v| cap_frequencies(v, limit)),
        _ => {}
    }
}

#[test]
fn every_example_runs() {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("examples");
    let mut names: Vec<String> = std::fs::read_dir(&dir)
        .unwrap()
        .map(|e| e.unwrap().path())
        .filter(|p| p.extension().is_some_and(|e| e == "json"))
        .map(|p| p.file_name().unwrap().to_string_lossy().into_owned())
        .collect();
    names.sort();
    assert!(names.len() >= 20, "{names:?}");
    std::thread::scope(|scope| {
        for name in &names {
            scope.spawn(move || {
                let mut value = example(name, &short());
                cap_frequencies(&mut value, 50);
                let r = run(&format!("example_{name}"), &value);
                assert!(
                    r.report_row("potential_energy_per_particle_K")
                        .iter()
                        .all(|e| e.is_finite()),
                    "{name}"
                );
            });
        }
    });
}

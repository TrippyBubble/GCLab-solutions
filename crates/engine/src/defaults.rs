//! Default settings of every tool, in one answer (`app.defaults`). Most come from the core's own `Default`;
//! the few that the core leaves to the caller carry the app's own values.

use gclab_core::{annotation, clone_compare, codon, consensus, crispr, genefinder, msa, mutagenesis, orf, overlap_pcr, primers, profiles, qpcr, repeats, rnafold, thermo};
use serde_json::{json, Value};

/// CRISPR guide search: SpCas9, spacer GC 30–80 %, runs up to 4, off-targets up to 3 mismatches, seed 12 nt.
fn crispr() -> crispr::CrisprSettings {
    crispr::CrisprSettings {
        nuclease: crispr::CrisprNuclease::all().into_iter().next().expect("the core lists SpCas9 first"),
        gc_range: (30.0, 80.0),
        max_run: 4,
        off_target_mismatches: 3,
        seed_length: 12,
        hairpin_dg: -3.0,
        region: None,
        limit: 50,
        strict: false,
        conditions: thermo::TmConditions::default(),
    }
}

/// qPCR primers: 18–25 nt, target Tm 60 °C, GC 40–60 %, runs up to 4; the rest as in ordinary primer design.
fn qpcr_primers() -> primers::PrimerDesignSettings {
    primers::PrimerDesignSettings { min_length: 18, max_length: 25, target_tm: 60.0, gc_min: 40.0, gc_max: 60.0, max_poly_x: 4, ..Default::default() }
}

fn qpcr() -> qpcr::QpcrSettings {
    qpcr::QpcrSettings {
        mode: qpcr::QpcrMode::Probe,
        product_length: (70, 150),
        primers: qpcr_primers(),
        probe: qpcr::QpcrProbeSettings::default(),
        conditions: thermo::TmConditions::default(),
        limit: 5,
        shortlist: 30,
        spacing: 5,
        multi_product_penalty: 10.0,
    }
}

fn overlap_pcr() -> overlap_pcr::Settings {
    overlap_pcr::Settings {
        target_tm: 60.0, min_overlap: 15, max_overlap: 40, min_anneal: 18, max_anneal: 30, weak_overlap_tm: 50.0, strong_overlap_tm: 72.0,
        pair_tm_tolerance: 5.0, min_gc: 40.0, max_gc: 65.0, max_run: 5, conditions: thermo::TmConditions::default(),
    }
}

/// Codon optimiser without the organism table (`usage` is filled in by the window from `codon.library`).
fn codon() -> Value {
    json!({
        "code": 1, "style": codon::Style::Frequent, "minFraction": 0.1, "gcRange": [30.0, 70.0], "windowSize": 50,
        "windowGCRange": [25.0, 75.0], "avoid": [], "avoidEnzymes": [], "maxRun": 6, "maxRepeat": 15,
        "keepFirstCodon": true, "keepStopCodon": true, "rounds": 100,
    })
}

pub fn all() -> Value {
    json!({
        "tm": thermo::TmConditions::default(),
        "tmPrimer3": thermo::TmConditions::primer3(),
        "orf": orf::OrfSettings::default(),
        "primerDesign": primers::PrimerDesignSettings::default(),
        "crispr": crispr(),
        "nucleases": crispr::CrisprNuclease::all(),
        "qpcr": qpcr(),
        "qpcrProbe": qpcr::QpcrProbeSettings::default(),
        "overlapPCR": overlap_pcr(),
        "codon": codon(),
        // Sequencing plan: read length, lead-in and overlap have no defaults (the user enters them or takes them from
        // loaded reads); only the primer rules and conditions start from the usual ones.
        "sequencing": { "design": primers::PrimerDesignSettings::default(), "conditions": thermo::TmConditions::default() },
        "mutagenesis": mutagenesis::Settings::default(),
        "cloneCompare": clone_compare::Settings::default(),
        "profiles": profiles::ProfileSettings::default(),
        "geneFinder": genefinder::GeneFinderSettings::default(),
        "repeats": repeats::RepeatSettings::default(),
        "msa": msa::Settings::default(),
        "annotation": annotation::AnnotatorSettings::default(),
        "rnafold": rnafold::Options::default(),
        "consensus": consensus::ConsensusOptions::default(),
        "commonEnzymes": gclab_core::enzymes::COMMON_NAMES,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Every default the window sends back must be something the core accepts.
    #[test]
    fn defaults_fit_the_core_types() {
        let d = all();
        let _: crispr::CrisprSettings = serde_json::from_value(d["crispr"].clone()).unwrap();
        let _: qpcr::QpcrSettings = serde_json::from_value(d["qpcr"].clone()).unwrap();
        let _: overlap_pcr::Settings = serde_json::from_value(d["overlapPCR"].clone()).unwrap();
        let mut plan = d["sequencing"].clone();
        for key in ["usableLength", "leadIn", "overlap"] { plan[key] = json!(100); }
        let _: gclab_core::sequencing_plan::Settings = serde_json::from_value(plan).unwrap();
        let mut c = d["codon"].clone();
        c["usage"] = serde_json::to_value(&codon::library().1[0]).unwrap();
        let _: codon::OptimizerSettings = serde_json::from_value(c).unwrap();
    }
}

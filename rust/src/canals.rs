/// Manual canal/strait waypoints that must appear in the graph.
/// These are man-made or narrow natural waterways that get incorrectly
/// classified as land by the NE polygon data.

pub struct CanalPassage {
    pub name: &'static str,
    pub waypoints: &'static [[f64; 2]], // [lon, lat] pairs
}

/// Canals and straits that need manual injection.
/// Waypoints form a path through each waterway.
pub static CANALS: &[CanalPassage] = &[
    CanalPassage {
        name: "Suez Canal",
        // 28 waypoints derived from OpenStreetMap canal centerline,
        // simplified from 92 original nodes with Douglas-Peucker ε=0.001
        waypoints: &[
            [32.3263, 31.2757],  // Port Said entrance
            [32.3067, 31.2505],  // Port Said approach channel
            [32.3047, 31.2402],
            [32.3043, 31.2200],  // South of Port Said
            [32.3177, 30.8114],  // North of Lake Timsah
            [32.3353, 30.7482],  // Lake Timsah / Ismailia
            [32.3437, 30.7128],
            [32.3440, 30.7050],  // South of Lake Timsah
            [32.3243, 30.6200],  // Entering Great Bitter Lake
            [32.3048, 30.5809],  // Great Bitter Lake (west shore)
            [32.3039, 30.5656],  // Great Bitter Lake center
            [32.3088, 30.5496],
            [32.3342, 30.5181],  // Great Bitter Lake (south)
            [32.3390, 30.5061],
            [32.3500, 30.4522],  // Little Bitter Lake
            [32.3578, 30.4352],
            [32.3729, 30.3606],  // South of Little Bitter Lake
            [32.4428, 30.2827],  // Curve eastward
            [32.5292, 30.2532],  // Southern canal section
            [32.5387, 30.2429],
            [32.5654, 30.2010],  // Approaching Gulf of Suez
            [32.5685, 30.1865],
            [32.5731, 30.0537],  // South of canal
            [32.5868, 29.9728],  // Port Tewfik approach
            [32.5841, 29.9576],
            [32.5805, 29.9506],
            [32.5759, 29.9436],
            [32.5607, 29.9303],  // Suez / Port Tewfik entrance
        ],
    },
    CanalPassage {
        name: "Panama Canal",
        // Traced mid-channel through OpenStreetMap water, Limon Bay to Flamenco Island.
        waypoints: &[
            [-79.9170, 9.3830],
            [-79.9170, 9.3671],
            [-79.9203, 9.3639],
            [-79.9207, 9.3483],
            [-79.9212, 9.3328],
            [-79.9216, 9.3172],
            [-79.9192, 9.3131],
            [-79.9184, 9.3034],
            [-79.9165, 9.2998],
            [-79.9136, 9.2800],
            [-79.9107, 9.2602],
            [-79.9074, 9.2570],
            [-79.9017, 9.2570],
            [-79.8889, 9.2439],
            [-79.8761, 9.2309],
            [-79.8750, 9.2241],
            [-79.8754, 9.2076],
            [-79.8758, 9.1910],
            [-79.8717, 9.1870],
            [-79.8676, 9.1867],
            [-79.8619, 9.1813],
            [-79.8553, 9.1813],
            [-79.8490, 9.1848],
            [-79.8460, 9.1848],
            [-79.8387, 9.1815],
            [-79.8343, 9.1772],
            [-79.8307, 9.1761],
            [-79.8280, 9.1734],
            [-79.8237, 9.1734],
            [-79.8138, 9.1631],
            [-79.8137, 9.1475],
            [-79.8136, 9.1319],
            [-79.8026, 9.1205],
            [-79.7890, 9.1164],
            [-79.7827, 9.1167],
            [-79.7718, 9.1118],
            [-79.7682, 9.1118],
            [-79.7549, 9.1205],
            [-79.7459, 9.1213],
            [-79.7314, 9.1183],
            [-79.7207, 9.1183],
            [-79.7169, 9.1161],
            [-79.7090, 9.1159],
            [-79.7003, 9.1115],
            [-79.6970, 9.1110],
            [-79.6924, 9.1077],
            [-79.6883, 9.1026],
            [-79.6798, 9.0877],
            [-79.6732, 9.0722],
            [-79.6700, 9.0670],
            [-79.6560, 9.0551],
            [-79.6468, 9.0421],
            [-79.6410, 9.0361],
            [-79.6269, 9.0255],
            [-79.6118, 9.0109],
            [-79.6024, 8.9987],
            [-79.5929, 8.9865],
            [-79.5834, 8.9742],
            [-79.5777, 8.9696],
            [-79.5747, 8.9650],
            [-79.5706, 8.9580],
            [-79.5701, 8.9474],
            [-79.5608, 8.9382],
            [-79.5602, 8.9306],
            [-79.5451, 8.9153],
            [-79.5300, 8.9000],
        ],
    },
];

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn corinth_is_not_in_the_default_graph() {
        assert!(
            CANALS.iter().all(|c| !c.name.contains("Corinth")),
            "the Corinth Canal is 21m wide; ocean cruise ships go round the Peloponnese"
        );
    }
}

use crate::Raster;

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum AreaGoal {
    LowestScore(f64),
    TotalCells(usize),
}

#[derive(Debug, Clone, PartialEq)]
pub struct BestArea {
    pub cell_count: usize,
    pub mean_score: f64,
}

#[derive(Debug, Clone)]
pub struct BestAreas {
    pub areas: Vec<BestArea>,
    pub ranks: Raster,
    pub lowest_score: f64,
}

const NOT_JOINED: u32 = u32::MAX;

struct JoinedCells {
    parents: Vec<u32>,
    cell_counts: Vec<u32>,
    score_sums: Vec<f64>,
    fewest_cells: usize,
    cells_in_large_areas: usize,
}

impl JoinedCells {
    fn root(&mut self, mut cell: usize) -> usize {
        while self.parents[cell] as usize != cell {
            let above = self.parents[cell] as usize;
            self.parents[cell] = self.parents[above];
            cell = self.parents[cell] as usize;
        }
        cell
    }

    fn counted(&self, root: usize) -> usize {
        let cells = self.cell_counts[root] as usize;
        if cells >= self.fewest_cells { cells } else { 0 }
    }

    fn add(&mut self, cell: usize, score: f64) {
        self.parents[cell] = cell as u32;
        self.cell_counts[cell] = 1;
        self.score_sums[cell] = score;
        self.cells_in_large_areas += self.counted(cell);
    }

    fn join(&mut self, one: usize, other: usize) {
        if self.parents[other] == NOT_JOINED {
            return;
        }
        let (one, other) = (self.root(one), self.root(other));
        if one == other {
            return;
        }
        let (large, small) = match self.cell_counts[one] >= self.cell_counts[other] {
            true => (one, other),
            false => (other, one),
        };
        self.cells_in_large_areas -= self.counted(large) + self.counted(small);
        self.parents[small] = large as u32;
        self.cell_counts[large] += self.cell_counts[small];
        self.score_sums[large] += self.score_sums[small];
        self.cells_in_large_areas += self.counted(large);
    }
}

pub fn best_areas(scores: &Raster, fewest_cells: usize, goal: AreaGoal) -> BestAreas {
    let (width, height) = (scores.width(), scores.height());
    let values = scores.data();
    assert!(
        values.len() < NOT_JOINED as usize,
        "cells are numbered with 32 bits"
    );
    let is_wanted = |score: f64| match goal {
        AreaGoal::LowestScore(lowest) => score >= lowest,
        AreaGoal::TotalCells(_) => true,
    };
    let mut best_first: Vec<u32> = (0..values.len() as u32)
        .filter(|&cell| {
            let score = values[cell as usize];
            !scores.is_nodata(score) && is_wanted(score)
        })
        .collect();
    best_first
        .sort_unstable_by(|&one, &other| values[other as usize].total_cmp(&values[one as usize]));
    let mut joined = JoinedCells {
        parents: vec![NOT_JOINED; values.len()],
        cell_counts: vec![0; values.len()],
        score_sums: vec![0.0; values.len()],
        fewest_cells,
        cells_in_large_areas: 0,
    };
    let mut lowest_score = match goal {
        AreaGoal::LowestScore(lowest) => lowest,
        AreaGoal::TotalCells(_) => f64::NAN,
    };
    for equal in best_first.chunk_by(|&one, &other| values[one as usize] == values[other as usize])
    {
        if let AreaGoal::TotalCells(wanted) = goal {
            if joined.cells_in_large_areas >= wanted {
                break;
            }
            lowest_score = values[equal[0] as usize];
        }
        for &cell in equal {
            let cell = cell as usize;
            let (row, column) = (cell / width, cell % width);
            joined.add(cell, values[cell]);
            if row > 0 {
                joined.join(cell, cell - width);
            }
            if row + 1 < height {
                joined.join(cell, cell + width);
            }
            if column > 0 {
                joined.join(cell, cell - 1);
            }
            if column + 1 < width {
                joined.join(cell, cell + 1);
            }
        }
    }
    drop(best_first);
    let is_area = |&cell: &usize| {
        joined.parents[cell] as usize == cell && joined.cell_counts[cell] as usize >= fewest_cells
    };
    let mut roots: Vec<usize> = (0..values.len()).filter(is_area).collect();
    let mean = |root: usize| joined.score_sums[root] / f64::from(joined.cell_counts[root]);
    roots.sort_by(|&one, &other| {
        // means of equal scores differ in the last digits of f64 when the areas differ in size
        let by_mean = (mean(other) as f32).total_cmp(&(mean(one) as f32));
        by_mean.then(joined.cell_counts[other].cmp(&joined.cell_counts[one]))
    });
    let areas = roots
        .iter()
        .map(|&root| BestArea {
            cell_count: joined.cell_counts[root] as usize,
            mean_score: mean(root),
        })
        .collect();
    let mut ranks_of_roots = std::mem::take(&mut joined.cell_counts);
    ranks_of_roots.fill(0);
    for (index, &root) in roots.iter().enumerate() {
        ranks_of_roots[root] = index as u32 + 1;
    }
    let ranks = (0..values.len())
        .map(|cell| {
            if joined.parents[cell] == NOT_JOINED {
                return f64::NAN;
            }
            match ranks_of_roots[joined.root(cell)] {
                0 => f64::NAN,
                rank => f64::from(rank),
            }
        })
        .collect();
    BestAreas {
        areas,
        ranks: Raster::from_vec(width, height, ranks, scores.cell_size, f64::NAN)
            .expect("one rank for each cell"),
        lowest_score,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const NONE: f64 = f64::NAN;

    fn scores() -> Raster {
        // the 0.9 in the corner touches the 0.8 beside it at a corner only
        #[rustfmt::skip]
        let cells = vec![
            0.7, 0.7, 0.1, 0.8, 0.8,
            0.7, 0.5, 0.1, 0.8, 0.1,
            0.1, 0.1, 0.9, 0.1, NONE,
            0.6, 0.6, 0.6, 0.6, 0.6,
        ];
        Raster::from_vec(5, 4, cells, 10.0, NONE).unwrap()
    }

    fn ranks(found: &BestAreas) -> Vec<u32> {
        let ranks = found.ranks.data().iter();
        ranks
            .map(|rank| if rank.is_nan() { 0 } else { *rank as u32 })
            .collect()
    }

    fn assert_areas(found: &BestAreas, expected: &[(usize, f64)]) {
        assert_eq!(found.areas.len(), expected.len(), "{:?}", found.areas);
        for (area, (cells, mean)) in found.areas.iter().zip(expected) {
            assert_eq!(area.cell_count, *cells);
            assert!(
                (area.mean_score - mean).abs() < 1e-12,
                "{}",
                area.mean_score
            );
        }
    }

    #[test]
    fn areas_over_a_score_are_ranked_by_their_mean() {
        let found = best_areas(&scores(), 3, AreaGoal::LowestScore(0.55));
        // 0.9 and five times 0.6 are one area
        assert_areas(&found, &[(3, 0.8), (3, 0.7), (6, 0.65)]);
        #[rustfmt::skip]
        let expected = [
            2, 2, 0, 1, 1,
            2, 0, 0, 1, 0,
            0, 0, 3, 0, 0,
            3, 3, 3, 3, 3,
        ];
        assert_eq!(ranks(&found), expected);
    }

    #[test]
    fn areas_with_equal_scores_are_ranked_by_size() {
        // the sum of 25 such scores over 25 is not that of 60 over 60 in the last digit
        let score: f64 = 14.0 / 15.0;
        let sizes = [25, 3, 60, 5, 17, 40, 8, 12];
        let cells = (0..16 * 60).map(|index| match (index / 60, index % 60) {
            (row, column) if row % 2 == 0 && column < sizes[row / 2] => score,
            _ => NONE,
        });
        let strips = Raster::from_vec(60, 16, cells.collect(), 10.0, NONE).unwrap();
        let found = best_areas(&strips, 1, AreaGoal::LowestScore(0.5));
        let found: Vec<usize> = found.areas.iter().map(|area| area.cell_count).collect();
        assert_eq!(found, [60, 40, 25, 17, 12, 8, 5, 3]);
    }

    #[test]
    fn a_limit_that_is_met_exactly_is_enough() {
        let found = best_areas(&scores(), 3, AreaGoal::LowestScore(0.7));
        assert_areas(&found, &[(3, 0.8), (3, 0.7)]);
        let found = best_areas(&scores(), 3, AreaGoal::TotalCells(3));
        assert_areas(&found, &[(3, 0.8)]);
    }

    #[test]
    fn a_wanted_total_lowers_the_score_until_large_areas_add_up_to_it() {
        let found = best_areas(&scores(), 3, AreaGoal::TotalCells(4));
        // the single 0.9 is too small to count, and the 0.8 are 3 cells
        assert_areas(&found, &[(3, 0.8), (3, 0.7)]);
        assert_eq!(found.lowest_score, 0.7);
        let more = best_areas(&scores(), 3, AreaGoal::TotalCells(7));
        assert_areas(&more, &[(3, 0.8), (3, 0.7), (6, 0.65)]);
        assert_eq!(more.lowest_score, 0.6);
    }

    #[test]
    fn a_total_that_is_not_there_gives_all_ground_with_a_score() {
        let found = best_areas(&scores(), 3, AreaGoal::TotalCells(100));
        assert_eq!(found.areas.len(), 1);
        assert_eq!(found.areas[0].cell_count, 19);
        assert_eq!(found.lowest_score, 0.1);
        assert!(
            best_areas(&scores(), 3, AreaGoal::LowestScore(0.95))
                .areas
                .is_empty()
        );
    }
}

use core::hash::Hash;
use crate::bloom::CascadingBloomFilter;

/// Calculates the optimal size `m` of the bloom filter in bits given `n` (expected
/// number of elements in bloom filter) and `p` (tolerable false positive rate).
#[inline]
fn optimal_m(n: usize, p: f32) -> usize {
    let fact = -(n as f32) * p.ln();
    let div = 2f32.ln().powi(2);
    let m: f32 = fact / div;
    m.ceil() as usize
}

/// Calculates the optimal `hashes` (number of hash function) given `n` (expected number of
/// elements in bloom filter) and `m` (size of bloom filter in bits).
#[inline]
fn optimal_k(n: usize, m: usize) -> usize {
    let k: f32 = (m as f32 * 2f32.ln()) / n as f32;
    k.ceil() as usize
}

pub struct FilterLowAbundances {
    filters: CascadingBloomFilter
}

impl FilterLowAbundances {
    pub fn new(abundances: &Vec<usize>, nb_elements: usize, ratio_min: f32) -> Self {
        let mut sum_abundances = 0;
        let mut filter_sizes = Vec::new();
        let mut nb_hashes = Vec::new();
        let mut fp_rate = 0.1;
        let mut fp_remaining = 0;
        for ab in abundances {
            filter_sizes.push(optimal_m(nb_elements - sum_abundances + fp_remaining, fp_rate));
            eprintln!("{} elements, taille : {}", nb_elements - sum_abundances + fp_remaining,
                      optimal_m(nb_elements - sum_abundances, fp_rate));
            nb_hashes.push(optimal_k(nb_elements - sum_abundances + fp_remaining,
                                     filter_sizes[filter_sizes.len()-1]));
            sum_abundances += ab;
            fp_remaining = ((fp_remaining + ab) as f32 * fp_rate) as usize;
            fp_rate = f32::min(0.0001, fp_rate / 5.0);
            eprintln!("sum_abundances = {}", sum_abundances);
            if (sum_abundances as f32) >= (nb_elements as f32) * ratio_min
                || filter_sizes.len() >= abundances.len() - 2{
                break;
            }
        }
        Self {
            filters: CascadingBloomFilter::new(&filter_sizes,
                                               &nb_hashes)
        }
    }

    pub fn add<T: Hash>(&mut self, elem: T) -> usize {
        match self.filters.insert(elem) {
            Some(n) => return n,
            None => return self.nb_filters()
        }
    }
    
    pub fn nb_filters(&mut self) -> usize {
        self.filters.nb_filters()
    }

    pub fn nb_bits(&mut self) -> usize {
        self.filters.nb_bits()
    }
}

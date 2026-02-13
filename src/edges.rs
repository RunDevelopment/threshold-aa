// This controls the underlying integer type used for the bitmap.
// From my experiments, u32 performs the best.
type U = u32;
const BITS: usize = U::BITS as usize;

pub fn find_edges(data: &[u8], w: usize, h: usize) -> EdgeMap {
    let blocks_per_line = w.div_ceil(BITS);

    // step 1: convert the data into a bitmap
    let mut data_bits: Box<[U]> = vec![0; blocks_per_line * h].into_boxed_slice();
    for y in 0..h {
        let whole = w / BITS; // number of whole 32-bit blocks
        let rem = w % BITS; // remaining bits in the last block

        // process whole blocks
        for b in 0..whole {
            let offset = b * BITS;
            let mut bits = 0;

            for x in 0..BITS {
                let i = y * w + offset + x;
                bits |= ((data[i] != 0) as U) << x;
            }

            data_bits[y * blocks_per_line + b] = bits;
        }

        // process remainder
        if rem > 0 {
            let offset = whole * BITS;
            let mut bits = 0;

            for x in 0..rem {
                let i = y * w + offset + x;
                bits |= ((data[i] != 0) as U) << x;
            }

            data_bits[y * blocks_per_line + whole] = bits;
        }
    }

    // step 2: find edges in the bitmap
    let mut edges: Box<[U]> = vec![0; blocks_per_line * h].into_boxed_slice();

    for y in 0..h {
        let row_offset = y * blocks_per_line;
        let row_offset_m1 = y.saturating_sub(1) * blocks_per_line;
        let row_offset_p1 = (y + 1).min(h - 1) * blocks_per_line;

        for b in 0..blocks_per_line {
            let b0 = data_bits[row_offset + b];
            let bn = if b + 1 < blocks_per_line {
                data_bits[row_offset + b + 1]
            } else {
                0
            };
            let bp = if b > 0 {
                data_bits[row_offset + b - 1]
            } else {
                0
            };
            let e = (b0 ^ (b0 << 1 | bp >> (BITS - 1))) | (b0 ^ (b0 >> 1 | bn << (BITS - 1)));
            edges[row_offset + b] |= e;
            edges[row_offset_m1 + b] |= e;
            edges[row_offset_p1 + b] |= e;
        }
    }

    for b in 0..blocks_per_line {
        for y in 1..h {
            let i0 = (y - 1) * blocks_per_line + b;
            let i1 = y * blocks_per_line + b;
            let e = data_bits[i0] ^ data_bits[i1];
            edges[i0] |= e;
            edges[i1] |= e;
            if b > 0 {
                edges[i0 - 1] |= e << (BITS - 1);
                edges[i1 - 1] |= e << (BITS - 1);
            }
            if b < blocks_per_line - 1 {
                edges[i0 + 1] |= e >> (BITS - 1);
                edges[i1 + 1] |= e >> (BITS - 1);
            }
        }
    }

    EdgeMap {
        edges,
        blocks_per_line,
        width: w,
        height: h,
    }
}
pub struct EdgeMap {
    edges: Box<[U]>,
    blocks_per_line: usize,
    width: usize,
    #[allow(unused)]
    height: usize,
}
impl EdgeMap {
    #[allow(unused)]
    pub fn is_edge(&self, x: usize, y: usize) -> bool {
        debug_assert!(x < self.width && y < self.height);

        self.edges[y * self.blocks_per_line + x / BITS] & (1 << (x % BITS)) != 0
    }

    pub fn iter_x(&self, y: usize) -> XIter<'_> {
        XIter {
            width: self.width,
            blocks: &self.edges[y * self.blocks_per_line..],
            x: 0,
        }
    }
}
pub struct XIter<'a> {
    width: usize,
    blocks: &'a [U],
    x: usize,
}
impl<'a> Iterator for XIter<'a> {
    type Item = usize;

    fn next(&mut self) -> Option<Self::Item> {
        while self.x < self.width {
            let x = self.x;
            let block = self.blocks[x / BITS];
            let block_index = x % BITS;
            let block = block >> block_index;
            if block & 1 != 0 {
                self.x += 1;
                return Some(x);
            }

            if block == 0 {
                self.x = x / BITS * BITS + BITS; // skip to next block
            } else {
                self.x += block.trailing_zeros() as usize; // move to next one bit
            }
        }

        None
    }
}

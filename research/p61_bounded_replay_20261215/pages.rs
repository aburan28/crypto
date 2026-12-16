// Synthetic unsigned multisets. The pool models low bits only. High fields,
// stream descriptors, the reference sort and test counters are separate.
use std::collections::VecDeque;

const INPUT: usize = 13;
const OUTPUT: usize = 9;
const MAX: u64 = (1 << 41) - 1;

struct Page {
    owner: Option<usize>,
    data: u64,
}

struct Pool {
    width: usize,
    limit: usize,
    pages: Vec<Page>,
    free: Vec<usize>,
    peak: usize,
    reused: usize,
    partial: usize,
}

impl Pool {
    fn take(&mut self, owner: usize) -> usize {
        let id = if let Some(id) = self.free.pop() {
            self.reused += 1;
            id
        } else {
            assert!(self.pages.len() < self.limit);
            self.pages.push(Page { owner: None, data: 0 });
            self.pages.len() - 1
        };
        let page = &mut self.pages[id];
        assert_eq!(page.owner, None);
        page.owner = Some(owner);
        page.data = 0;
        let live = self.pages.len() - self.free.len();
        self.peak = self.peak.max(live);
        assert!(live <= self.limit);
        id
    }

    fn release(&mut self, id: usize, owner: usize) {
        assert_eq!(self.pages[id].owner, Some(owner));
        self.pages[id].owner = None;
        self.free.push(id);
    }
}

// A stream is fully written before its first read. Reads return entire pages
// only when the last bit on them is consumed or the stream becomes empty.
struct Stream {
    id: usize,
    bits: usize,
    high: VecDeque<u64>,
    ids: VecDeque<usize>,
    head: usize,
    tail: usize,
}

impl Stream {
    fn new(id: usize, bits: usize) -> Self {
        Self { id, bits, high: VecDeque::new(), ids: VecDeque::new(), head: 0, tail: 0 }
    }

    fn push(&mut self, pool: &mut Pool, value: u64) {
        assert!(value <= MAX);
        self.high.push_back(value >> self.bits);
        for bit in 0..self.bits {
            if self.tail == 0 {
                self.ids.push_back(pool.take(self.id));
            }
            let page = &mut pool.pages[*self.ids.back().unwrap()];
            assert_eq!(page.owner, Some(self.id));
            page.data |= ((value >> bit) & 1) << self.tail;
            self.tail = (self.tail + 1) % pool.width;
        }
    }

    fn front(&self, pool: &Pool) -> Option<u64> {
        let mut value = *self.high.front()? << self.bits;
        for bit in 0..self.bits {
            let i = self.head + bit;
            let page = &pool.pages[self.ids[i / pool.width]];
            assert_eq!(page.owner, Some(self.id));
            value |= ((page.data >> (i % pool.width)) & 1) << bit;
        }
        Some(value)
    }

    fn consume(&mut self, pool: &mut Pool) {
        self.high.pop_front().unwrap();
        self.head += self.bits;
        while self.head >= pool.width {
            pool.release(self.ids.pop_front().unwrap(), self.id);
            self.head -= pool.width;
        }
        if self.high.is_empty() {
            assert_eq!(self.head, self.tail);
            if self.tail != 0 {
                pool.partial += 1;
                pool.release(self.ids.pop_front().unwrap(), self.id);
            }
            assert!(self.ids.is_empty());
        }
    }
}

#[derive(Default)]
struct Stats {
    cases: usize,
    items: usize,
    duplicates: usize,
    peak: usize,
    limit: usize,
    min_slack: usize,
    reused: usize,
    partial: usize,
}

impl Stats {
    fn check(&mut self, width: usize, mut runs: Vec<Vec<u64>>) {
        assert!((1..=64).contains(&width));
        let s = runs.len();
        let mut expected: Vec<_> = runs.iter().flatten().copied().collect();
        expected.sort_unstable();
        let m = expected.len();
        let limit = (INPUT * m).div_ceil(width) + 2*s + 2;
        let mut pool = Pool {
            width, limit, pages: Vec::new(), free: Vec::new(),
            peak: 0, reused: 0, partial: 0,
        };
        let mut streams = Vec::new();
        for (id, run) in runs.iter_mut().enumerate() {
            run.sort_unstable();
            let mut stream = Stream::new(id, INPUT);
            for &value in run.iter() {
                stream.push(&mut pool, value);
            }
            streams.push(stream);
        }
        drop(runs);
        let mut out = Stream::new(s, OUTPUT);
        let mut heads: Vec<_> = streams.iter().map(|a| a.front(&pool)).collect();
        for _ in 0..m {
            let (value, i) = heads.iter().enumerate()
                .filter_map(|(i, &v)| v.map(|x| (x, i))).min().unwrap();
            streams[i].consume(&mut pool);
            heads[i] = streams[i].front(&pool);
            out.push(&mut pool, value);
        }
        assert!(heads.iter().all(Option::is_none));
        assert!(pool.pages.iter().all(|p| p.owner.is_none() || p.owner == Some(s)));
        assert_eq!(pool.pages.len() - pool.free.len(), (OUTPUT * m).div_ceil(width));
        for &value in &expected {
            assert_eq!(out.front(&pool), Some(value));
            out.consume(&mut pool);
        }
        assert_eq!(out.front(&pool), None);
        assert!(pool.pages.iter().all(|p| p.owner.is_none()));
        assert_eq!(pool.pages.len(), pool.free.len());
        assert_eq!(pool.peak, pool.pages.len());
        let slack = limit - pool.peak;
        self.min_slack = if self.cases == 0 { slack } else { self.min_slack.min(slack) };
        self.cases += 1;
        self.items += m;
        self.duplicates += expected.windows(2).filter(|p| p[0] == p[1]).count();
        self.peak = self.peak.max(pool.peak);
        self.limit = self.limit.max(limit);
        self.reused += pool.reused;
        self.partial += pool.partial;
    }

    fn report(&self, name: &str, width: usize, streams: usize) {
        assert!(self.reused > 0);
        println!("{name},{width},{streams},{},{},{},{},{},{},{},{}",
            self.cases, self.items, self.duplicates, self.peak,
            self.limit, self.min_slack, self.reused, self.partial);
    }
}

fn exhaustive(width: usize) {
    let mut tiny = Stats::default();
    let values = [0, 511, 8191, 8192, MAX];
    // All tagged sequences of lengths zero through four, including ties.
    for len in 0..=4 {
        for mut n in 0..(3 * values.len()).pow(len) {
            let mut runs = vec![Vec::new(); 3];
            for _ in 0..len {
                runs[n % 3].push(values[n / 3 % values.len()]);
                n /= 3 * values.len();
            }
            tiny.check(width, runs);
        }
    }
    assert_eq!(tiny.cases, 54_241);
    tiny.report("tagged", width, 3);

    let mut order = Stats::default();
    // All assignments of eight strictly increasing ranks to three streams.
    for mut n in 0..3usize.pow(8) {
        let mut runs = vec![Vec::new(); 3];
        for i in 0..8 {
            runs[n % 3].push(i * MAX / 7);
            n /= 3;
        }
        order.check(width, runs);
    }
    assert_eq!(order.cases, 6_561);
    order.report("interleavings", width, 3);
}

fn skew(width: usize) {
    let mut stress = Stats::default();
    let mut single = vec![Vec::new(); 25];
    single[24] = (0..4097).rev().map(|i| (i % 257) * 8191).collect();
    stress.check(width, single);
    stress.check(width, vec![vec![MAX; 73]; 25]);
    stress.check(width, (0..25).map(|i| (0..97).map(|j| 25*j + i).collect()).collect());
    let mut tails = vec![vec![MAX, 0, 1 << 40]; 25];
    tails[0].extend((0..2049).map(|i| MAX - i * 513));
    stress.check(width, tails);
    stress.report("skew", width, 25);
}

fn main() {
    println!("case,page_bits,streams,cases,items,duplicate_items,max_live,max_limit,\
        min_slack,recycled_pages,partial_pages_released");
    for width in [1, 7, 9, 13, 17, 31, 64] {
        exhaustive(width);
        skew(width);
    }
}

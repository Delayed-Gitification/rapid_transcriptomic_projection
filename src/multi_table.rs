use crate::bam_util::hash_bytes64;

/// Compact open-addressing hash table storing multi-mapping read names in a single flat byte arena.
/// Exact byte equality is verified on every lookup (100% collision-safe) with minimal memory overhead.
pub struct MultiTable {
    arena: Vec<u8>,
    entries: Vec<MultiEntry>,
    slots: Vec<u32>,
}

#[derive(Clone, Copy)]
pub struct MultiEntry {
    name_off: u32,
    name_len: u16,
    pub total_nh: u32,
    pub next_hi: u32,
}

const EMPTY_SLOT: u32 = u32::MAX;

impl MultiTable {
    pub fn new() -> Self {
        Self {
            arena: Vec::new(),
            entries: Vec::new(),
            slots: Vec::new(),
        }
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.entries.len()
    }

    #[inline]
    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    #[inline]
    fn entry_key(&self, e: &MultiEntry) -> &[u8] {
        let start = e.name_off as usize;
        &self.arena[start..start + e.name_len as usize]
    }

    fn grow(&mut self) {
        let new_cap = if self.slots.is_empty() {
            1024
        } else {
            self.slots.len() * 2
        };
        let mask = new_cap - 1;
        let mut new_slots = vec![EMPTY_SLOT; new_cap];
        for (idx, e) in self.entries.iter().enumerate() {
            let key = &self.arena[e.name_off as usize..e.name_off as usize + e.name_len as usize];
            let mut slot = (hash_bytes64(key) as usize) & mask;
            while new_slots[slot] != EMPTY_SLOT {
                slot = (slot + 1) & mask;
            }
            new_slots[slot] = idx as u32;
        }
        self.slots = new_slots;
    }

    /// Add `delta` to `total_nh` for `qname`, inserting if absent.
    pub fn add_nh(&mut self, qname: &[u8], delta: u32) {
        if self.slots.is_empty() || (self.entries.len() + 1) * 10 >= self.slots.len() * 7 {
            self.grow();
        }
        let mask = self.slots.len() - 1;
        let mut slot = (hash_bytes64(qname) as usize) & mask;
        loop {
            let idx = self.slots[slot];
            if idx == EMPTY_SLOT {
                let name_off = self.arena.len() as u32;
                self.arena.extend_from_slice(qname);
                let new_idx = self.entries.len() as u32;
                self.entries.push(MultiEntry {
                    name_off,
                    name_len: qname.len() as u16,
                    total_nh: delta,
                    next_hi: 1,
                });
                self.slots[slot] = new_idx;
                return;
            }
            let e = &self.entries[idx as usize];
            if self.entry_key(e) == qname {
                self.entries[idx as usize].total_nh += delta;
                return;
            }
            slot = (slot + 1) & mask;
        }
    }

    /// Look up mutable entry by `qname`.
    #[inline]
    pub fn get_mut(&mut self, qname: &[u8]) -> Option<&mut MultiEntry> {
        if self.slots.is_empty() {
            return None;
        }
        let mask = self.slots.len() - 1;
        let mut slot = (hash_bytes64(qname) as usize) & mask;
        loop {
            let idx = self.slots[slot];
            if idx == EMPTY_SLOT {
                return None;
            }
            let e = &self.entries[idx as usize];
            if self.entry_key(e) == qname {
                return Some(&mut self.entries[idx as usize]);
            }
            slot = (slot + 1) & mask;
        }
    }
}

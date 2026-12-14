//! The binary reply for the external bridge: no field names, everything in declaration order. The reader parses the
//! fields in that same order, so the field order of the structures here must not be changed: comparing the binary reply
//! with the JSON reply, field by field, is the duty of whoever writes the bridge.
//!
//! Layout (everything little-endian):
//! - bool — u8; integers — i64; f32/f64 — f64 (NaN and infinities as they are);
//! - a string and bytes — u32 length + the bytes; char — like a string;
//! - Option — u8 (0 — none, 1 — some) + the value;
//! - a sequence and a tuple — u32 count + the elements;
//! - a struct — its fields in order, without a count; newtype — the value itself; unit — nothing;
//! - a map and an enumeration — u32 number of keys + all the keys as strings + all the values in the order of the keys
//!   (that way the decoder can hand out `allKeys` before reading the values; an enumeration has a single key — the name
//!   of the case).

use serde::ser::{self, Serialize};
use std::cell::Cell;

thread_local! { static ACTIVE: Cell<bool> = const { Cell::new(false) }; }

/// Whether a binary write is in progress right now (for types with a special form: sequences, records, base64).
pub fn active() -> bool { ACTIVE.with(|a| a.get()) }

pub fn to_vec<T: Serialize + ?Sized>(v: &T) -> Result<Vec<u8>, crate::json::Error> {
    let prev = ACTIVE.with(|a| a.replace(true));
    let mut out = Vec::with_capacity(1024);
    let r = v.serialize(&mut Ser { out: &mut out });
    ACTIVE.with(|a| a.set(prev));
    r.map(|_| out)
}

type Error = crate::json::Error;

pub struct Ser<'a> { out: &'a mut Vec<u8> }

impl<'a> Ser<'a> {
    fn u32(&mut self, n: usize) { self.out.extend_from_slice(&(n as u32).to_le_bytes()); }
    fn bytes(&mut self, b: &[u8]) { self.u32(b.len()); self.out.extend_from_slice(b); }
}

/// A sequence whose number of elements is not known in advance: the slot for the count is filled in at the end.
pub struct SeqW<'a, 'b> { ser: &'b mut Ser<'a>, at: usize, count: usize }
impl<'a, 'b> SeqW<'a, 'b> {
    fn new(ser: &'b mut Ser<'a>) -> Self { let at = ser.out.len(); ser.out.extend_from_slice(&[0; 4]); SeqW { ser, at, count: 0 } }
    fn finish(self) { let c = (self.count as u32).to_le_bytes(); self.ser.out[self.at..self.at + 4].copy_from_slice(&c); }
}

/// A map: keys and values are written into separate buffers, and at the end come the count, the keys, the values.
pub struct MapW<'a, 'b> { ser: &'b mut Ser<'a>, keys: Vec<Vec<u8>>, values: Vec<u8> }

pub struct StructW<'a, 'b> { ser: &'b mut Ser<'a> }

impl<'a, 'b> ser::Serializer for &'b mut Ser<'a> {
    type Ok = ();
    type Error = Error;
    type SerializeSeq = SeqW<'a, 'b>;
    type SerializeTuple = SeqW<'a, 'b>;
    type SerializeTupleStruct = SeqW<'a, 'b>;
    type SerializeTupleVariant = SeqW<'a, 'b>;
    type SerializeMap = MapW<'a, 'b>;
    type SerializeStruct = StructW<'a, 'b>;
    type SerializeStructVariant = StructW<'a, 'b>;

    fn serialize_bool(self, v: bool) -> Result<(), Error> { self.out.push(v as u8); Ok(()) }
    fn serialize_i8(self, v: i8) -> Result<(), Error> { self.serialize_i64(v as i64) }
    fn serialize_i16(self, v: i16) -> Result<(), Error> { self.serialize_i64(v as i64) }
    fn serialize_i32(self, v: i32) -> Result<(), Error> { self.serialize_i64(v as i64) }
    fn serialize_i64(self, v: i64) -> Result<(), Error> { self.out.extend_from_slice(&v.to_le_bytes()); Ok(()) }
    fn serialize_u8(self, v: u8) -> Result<(), Error> { self.serialize_i64(v as i64) }
    fn serialize_u16(self, v: u16) -> Result<(), Error> { self.serialize_i64(v as i64) }
    fn serialize_u32(self, v: u32) -> Result<(), Error> { self.serialize_i64(v as i64) }
    fn serialize_u64(self, v: u64) -> Result<(), Error> { self.serialize_i64(v as i64) }
    fn serialize_f32(self, v: f32) -> Result<(), Error> { self.serialize_f64(v as f64) }
    fn serialize_f64(self, v: f64) -> Result<(), Error> { self.out.extend_from_slice(&v.to_le_bytes()); Ok(()) }
    fn serialize_char(self, v: char) -> Result<(), Error> { self.bytes(v.encode_utf8(&mut [0; 4]).as_bytes()); Ok(()) }
    fn serialize_str(self, v: &str) -> Result<(), Error> { self.bytes(v.as_bytes()); Ok(()) }
    fn serialize_bytes(self, v: &[u8]) -> Result<(), Error> { self.bytes(v); Ok(()) }
    fn serialize_none(self) -> Result<(), Error> { self.out.push(0); Ok(()) }
    fn serialize_some<T: ?Sized + Serialize>(self, v: &T) -> Result<(), Error> { self.out.push(1); v.serialize(self) }
    fn serialize_unit(self) -> Result<(), Error> { Ok(()) }
    fn serialize_unit_struct(self, _: &'static str) -> Result<(), Error> { Ok(()) }
    fn serialize_unit_variant(self, _: &'static str, _: u32, variant: &'static str) -> Result<(), Error> {
        // A standalone case without payload is written as a string (like an enumeration with a string raw value).
        self.bytes(variant.as_bytes()); Ok(())
    }
    fn serialize_newtype_struct<T: ?Sized + Serialize>(self, _: &'static str, v: &T) -> Result<(), Error> { v.serialize(self) }
    fn serialize_newtype_variant<T: ?Sized + Serialize>(self, _: &'static str, _: u32, variant: &'static str, v: &T) -> Result<(), Error> {
        self.u32(1); self.bytes(variant.as_bytes()); v.serialize(self)
    }
    fn serialize_seq(self, _: Option<usize>) -> Result<SeqW<'a, 'b>, Error> { Ok(SeqW::new(self)) }
    fn serialize_tuple(self, _: usize) -> Result<SeqW<'a, 'b>, Error> { Ok(SeqW::new(self)) }
    fn serialize_tuple_struct(self, _: &'static str, _: usize) -> Result<SeqW<'a, 'b>, Error> { Ok(SeqW::new(self)) }
    fn serialize_tuple_variant(self, _: &'static str, _: u32, variant: &'static str, _: usize) -> Result<SeqW<'a, 'b>, Error> {
        self.u32(1); self.bytes(variant.as_bytes()); Ok(SeqW::new(self))
    }
    fn serialize_map(self, _: Option<usize>) -> Result<MapW<'a, 'b>, Error> { Ok(MapW { ser: self, keys: vec![], values: vec![] }) }
    fn serialize_struct(self, _: &'static str, _: usize) -> Result<StructW<'a, 'b>, Error> { Ok(StructW { ser: self }) }
    fn serialize_struct_variant(self, _: &'static str, _: u32, variant: &'static str, _: usize) -> Result<StructW<'a, 'b>, Error> {
        self.u32(1); self.bytes(variant.as_bytes()); Ok(StructW { ser: self })
    }
}

impl<'a, 'b> ser::SerializeSeq for SeqW<'a, 'b> {
    type Ok = (); type Error = Error;
    fn serialize_element<T: ?Sized + Serialize>(&mut self, v: &T) -> Result<(), Error> { self.count += 1; v.serialize(&mut *self.ser) }
    fn end(self) -> Result<(), Error> { self.finish(); Ok(()) }
}
impl<'a, 'b> ser::SerializeTuple for SeqW<'a, 'b> {
    type Ok = (); type Error = Error;
    fn serialize_element<T: ?Sized + Serialize>(&mut self, v: &T) -> Result<(), Error> { self.count += 1; v.serialize(&mut *self.ser) }
    fn end(self) -> Result<(), Error> { self.finish(); Ok(()) }
}
impl<'a, 'b> ser::SerializeTupleStruct for SeqW<'a, 'b> {
    type Ok = (); type Error = Error;
    fn serialize_field<T: ?Sized + Serialize>(&mut self, v: &T) -> Result<(), Error> { self.count += 1; v.serialize(&mut *self.ser) }
    fn end(self) -> Result<(), Error> { self.finish(); Ok(()) }
}
impl<'a, 'b> ser::SerializeTupleVariant for SeqW<'a, 'b> {
    type Ok = (); type Error = Error;
    fn serialize_field<T: ?Sized + Serialize>(&mut self, v: &T) -> Result<(), Error> { self.count += 1; v.serialize(&mut *self.ser) }
    fn end(self) -> Result<(), Error> { self.finish(); Ok(()) }
}

impl<'a, 'b> ser::SerializeMap for MapW<'a, 'b> {
    type Ok = (); type Error = Error;
    fn serialize_key<T: ?Sized + Serialize>(&mut self, k: &T) -> Result<(), Error> {
        let s = crate::json::to_vec(k)?;
        // The key is either a JSON string ("\"abc\"") or a number; in binary form it is the key's text without the quotes.
        let txt = if s.first() == Some(&b'"') { serde_json::from_slice::<String>(&s).map_err(|e| crate::json::Error(e.to_string()))? } else { String::from_utf8_lossy(&s).into_owned() };
        self.keys.push(txt.into_bytes());
        Ok(())
    }
    fn serialize_value<T: ?Sized + Serialize>(&mut self, v: &T) -> Result<(), Error> {
        v.serialize(&mut Ser { out: &mut self.values })
    }
    fn end(self) -> Result<(), Error> {
        self.ser.u32(self.keys.len());
        for k in &self.keys { self.ser.bytes(k); }
        self.ser.out.extend_from_slice(&self.values);
        Ok(())
    }
}

impl<'a, 'b> ser::SerializeStruct for StructW<'a, 'b> {
    type Ok = (); type Error = Error;
    fn serialize_field<T: ?Sized + Serialize>(&mut self, _: &'static str, v: &T) -> Result<(), Error> { v.serialize(&mut *self.ser) }
    fn end(self) -> Result<(), Error> { Ok(()) }
}
impl<'a, 'b> ser::SerializeStructVariant for StructW<'a, 'b> {
    type Ok = (); type Error = Error;
    fn serialize_field<T: ?Sized + Serialize>(&mut self, _: &'static str, v: &T) -> Result<(), Error> { v.serialize(&mut *self.ser) }
    fn end(self) -> Result<(), Error> { Ok(()) }
}

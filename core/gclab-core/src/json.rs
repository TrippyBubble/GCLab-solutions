//! JSON output for the bridge: like serde_json, except that non-numeric f64 values are written as the strings "nan",
//! "inf", "-inf" — which the decoder on the other side of the bridge understands — rather than as null.
//! Reading is plain serde_json; `de_f64` accepts non-numeric strings on input.

use serde::ser::{self, Serialize};
use std::fmt::Display;

#[derive(Debug)]
pub struct Error(pub String);
impl Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result { f.write_str(&self.0) }
}
impl std::error::Error for Error {}
impl ser::Error for Error {
    fn custom<T: Display>(msg: T) -> Self { Error(msg.to_string()) }
}

pub fn to_vec<T: Serialize + ?Sized>(v: &T) -> Result<Vec<u8>, Error> {
    let mut out = Vec::with_capacity(256);
    v.serialize(&mut Ser { out: &mut out })?;
    Ok(out)
}

pub fn to_string<T: Serialize + ?Sized>(v: &T) -> Result<String, Error> {
    Ok(String::from_utf8(to_vec(v)?).expect("utf8"))
}

pub struct Ser<'a> { out: &'a mut Vec<u8> }

/// Which bytes of a JSON string have to be escaped: control characters (< 0x20), the double quote and the backslash.
const NEEDS_ESCAPE: [bool; 256] = {
    let mut t = [false; 256];
    let mut i = 0;
    while i < 0x20 { t[i] = true; i += 1; }
    t[b'"' as usize] = true;
    t[b'\\' as usize] = true;
    t
};

fn write_str(out: &mut Vec<u8>, s: &str) {
    let b = s.as_bytes();
    out.reserve(b.len() + 2);
    out.push(b'"');
    let mut start = 0;
    let mut i = 0;
    while i < b.len() {
        // Eight bytes at a time: is there a double quote, a backslash or a control character among them (the check errs
        // on the safe side — when it is suspicious the bytes are examined one by one below).
        if i + 8 <= b.len() {
            const LO: u64 = 0x0101_0101_0101_0101;
            const HI: u64 = 0x8080_8080_8080_8080;
            let x = u64::from_le_bytes(b[i..i + 8].try_into().unwrap());
            let zero = |v: u64| v.wrapping_sub(LO) & !v & HI;
            let control = x.wrapping_sub(LO * 0x20) & !x & HI;
            if control | zero(x ^ (LO * b'"' as u64)) | zero(x ^ (LO * b'\\' as u64)) == 0 { i += 8; continue; }
        }
        let c = b[i];
        if !NEEDS_ESCAPE[c as usize] { i += 1; continue; }
        out.extend_from_slice(&b[start..i]);
        match c {
            b'"' => out.extend_from_slice(b"\\\""),
            b'\\' => out.extend_from_slice(b"\\\\"),
            b'\n' => out.extend_from_slice(b"\\n"),
            b'\r' => out.extend_from_slice(b"\\r"),
            b'\t' => out.extend_from_slice(b"\\t"),
            _ => {
                const HEX: &[u8; 16] = b"0123456789abcdef";
                out.extend_from_slice(&[b'\\', b'u', b'0', b'0', HEX[(c >> 4) as usize], HEX[(c & 15) as usize]]);
            }
        }
        i += 1;
        start = i;
    }
    out.extend_from_slice(&b[start..]);
    out.push(b'"');
}

/// An integer without an intermediate string (like `to_string`, but into a stack buffer).
#[inline]
pub(crate) fn push_u64(out: &mut Vec<u8>, mut v: u64) {
    let mut buf = [0u8; 20];
    let mut at = buf.len();
    loop {
        at -= 1;
        buf[at] = b'0' + (v % 10) as u8;
        v /= 10;
        if v == 0 { break; }
    }
    out.extend_from_slice(&buf[at..]);
}

#[inline]
pub(crate) fn push_i64(out: &mut Vec<u8>, v: i64) {
    if v < 0 { out.push(b'-'); }
    push_u64(out, v.unsigned_abs());
}

fn write_f64(out: &mut Vec<u8>, v: f64) {
    if v.is_nan() { out.extend_from_slice(b"\"nan\""); }
    else if v.is_infinite() { out.extend_from_slice(if v > 0.0 { b"\"inf\"" } else { b"\"-inf\"" }); }
    else if v == v.trunc() && v.abs() < 1e15 { push_i64(out, v as i64); /* -0 → 0 */ }
    else { use std::io::Write; let _ = write!(out, "{:?}", v); }
}

pub struct Compound<'a, 'b> { ser: &'b mut Ser<'a>, first: bool }

impl<'a, 'b> Compound<'a, 'b> {
    fn sep(&mut self) { if !self.first { self.ser.out.push(b','); } self.first = false; }
}

impl<'a, 'b> ser::Serializer for &'b mut Ser<'a> {
    type Ok = ();
    type Error = Error;
    type SerializeSeq = Compound<'a, 'b>;
    type SerializeTuple = Compound<'a, 'b>;
    type SerializeTupleStruct = Compound<'a, 'b>;
    type SerializeTupleVariant = Compound<'a, 'b>;
    type SerializeMap = Compound<'a, 'b>;
    type SerializeStruct = Compound<'a, 'b>;
    type SerializeStructVariant = Compound<'a, 'b>;

    fn serialize_bool(self, v: bool) -> Result<(), Error> { self.out.extend_from_slice(if v { b"true" } else { b"false" }); Ok(()) }
    fn serialize_i8(self, v: i8) -> Result<(), Error> { self.serialize_i64(v as i64) }
    fn serialize_i16(self, v: i16) -> Result<(), Error> { self.serialize_i64(v as i64) }
    fn serialize_i32(self, v: i32) -> Result<(), Error> { self.serialize_i64(v as i64) }
    fn serialize_i64(self, v: i64) -> Result<(), Error> { push_i64(self.out, v); Ok(()) }
    fn serialize_u8(self, v: u8) -> Result<(), Error> { self.serialize_u64(v as u64) }
    fn serialize_u16(self, v: u16) -> Result<(), Error> { self.serialize_u64(v as u64) }
    fn serialize_u32(self, v: u32) -> Result<(), Error> { self.serialize_u64(v as u64) }
    fn serialize_u64(self, v: u64) -> Result<(), Error> { push_u64(self.out, v); Ok(()) }
    fn serialize_f32(self, v: f32) -> Result<(), Error> { write_f64(self.out, v as f64); Ok(()) }
    fn serialize_f64(self, v: f64) -> Result<(), Error> { write_f64(self.out, v); Ok(()) }
    fn serialize_char(self, v: char) -> Result<(), Error> { write_str(self.out, v.encode_utf8(&mut [0; 4])); Ok(()) }
    fn serialize_str(self, v: &str) -> Result<(), Error> { write_str(self.out, v); Ok(()) }
    fn serialize_bytes(self, v: &[u8]) -> Result<(), Error> {
        use ser::SerializeSeq;
        let mut s = self.serialize_seq(Some(v.len()))?;
        for b in v { s.serialize_element(b)?; }
        s.end()
    }
    fn serialize_none(self) -> Result<(), Error> { self.out.extend_from_slice(b"null"); Ok(()) }
    fn serialize_some<T: ?Sized + Serialize>(self, v: &T) -> Result<(), Error> { v.serialize(self) }
    fn serialize_unit(self) -> Result<(), Error> { self.out.extend_from_slice(b"null"); Ok(()) }
    fn serialize_unit_struct(self, _: &'static str) -> Result<(), Error> { self.serialize_unit() }
    fn serialize_unit_variant(self, _: &'static str, _: u32, variant: &'static str) -> Result<(), Error> { write_str(self.out, variant); Ok(()) }
    fn serialize_newtype_struct<T: ?Sized + Serialize>(self, _: &'static str, v: &T) -> Result<(), Error> { v.serialize(self) }
    fn serialize_newtype_variant<T: ?Sized + Serialize>(self, _: &'static str, _: u32, variant: &'static str, v: &T) -> Result<(), Error> {
        self.out.push(b'{'); write_str(self.out, variant); self.out.push(b':');
        v.serialize(&mut *self)?;
        self.out.push(b'}'); Ok(())
    }
    fn serialize_seq(self, _: Option<usize>) -> Result<Compound<'a, 'b>, Error> { self.out.push(b'['); Ok(Compound { ser: self, first: true }) }
    fn serialize_tuple(self, n: usize) -> Result<Compound<'a, 'b>, Error> { self.serialize_seq(Some(n)) }
    fn serialize_tuple_struct(self, _: &'static str, n: usize) -> Result<Compound<'a, 'b>, Error> { self.serialize_seq(Some(n)) }
    fn serialize_tuple_variant(self, _: &'static str, _: u32, variant: &'static str, _: usize) -> Result<Compound<'a, 'b>, Error> {
        self.out.push(b'{'); write_str(self.out, variant); self.out.extend_from_slice(b":[");
        Ok(Compound { ser: self, first: true })
    }
    fn serialize_map(self, _: Option<usize>) -> Result<Compound<'a, 'b>, Error> { self.out.push(b'{'); Ok(Compound { ser: self, first: true }) }
    fn serialize_struct(self, _: &'static str, n: usize) -> Result<Compound<'a, 'b>, Error> { self.serialize_map(Some(n)) }
    fn serialize_struct_variant(self, _: &'static str, _: u32, variant: &'static str, _: usize) -> Result<Compound<'a, 'b>, Error> {
        self.out.push(b'{'); write_str(self.out, variant); self.out.extend_from_slice(b":{");
        Ok(Compound { ser: self, first: true })
    }
}

impl<'a, 'b> ser::SerializeSeq for Compound<'a, 'b> {
    type Ok = (); type Error = Error;
    fn serialize_element<T: ?Sized + Serialize>(&mut self, v: &T) -> Result<(), Error> { self.sep(); v.serialize(&mut *self.ser) }
    fn end(self) -> Result<(), Error> { self.ser.out.push(b']'); Ok(()) }
}
impl<'a, 'b> ser::SerializeTuple for Compound<'a, 'b> {
    type Ok = (); type Error = Error;
    fn serialize_element<T: ?Sized + Serialize>(&mut self, v: &T) -> Result<(), Error> { self.sep(); v.serialize(&mut *self.ser) }
    fn end(self) -> Result<(), Error> { self.ser.out.push(b']'); Ok(()) }
}
impl<'a, 'b> ser::SerializeTupleStruct for Compound<'a, 'b> {
    type Ok = (); type Error = Error;
    fn serialize_field<T: ?Sized + Serialize>(&mut self, v: &T) -> Result<(), Error> { self.sep(); v.serialize(&mut *self.ser) }
    fn end(self) -> Result<(), Error> { self.ser.out.push(b']'); Ok(()) }
}
impl<'a, 'b> ser::SerializeTupleVariant for Compound<'a, 'b> {
    type Ok = (); type Error = Error;
    fn serialize_field<T: ?Sized + Serialize>(&mut self, v: &T) -> Result<(), Error> { self.sep(); v.serialize(&mut *self.ser) }
    fn end(self) -> Result<(), Error> { self.ser.out.extend_from_slice(b"]}"); Ok(()) }
}

/// Map keys: strings as they are, numbers as strings (as in serde_json).
struct KeySer<'a> { out: &'a mut Vec<u8> }
macro_rules! key_num { ($($f:ident $t:ty),*) => { $(fn $f(self, v: $t) -> Result<(), Error> { write_str(self.out, &v.to_string()); Ok(()) })* } }
impl<'a> ser::Serializer for KeySer<'a> {
    type Ok = (); type Error = Error;
    type SerializeSeq = ser::Impossible<(), Error>; type SerializeTuple = ser::Impossible<(), Error>;
    type SerializeTupleStruct = ser::Impossible<(), Error>; type SerializeTupleVariant = ser::Impossible<(), Error>;
    type SerializeMap = ser::Impossible<(), Error>; type SerializeStruct = ser::Impossible<(), Error>;
    type SerializeStructVariant = ser::Impossible<(), Error>;
    fn serialize_str(self, v: &str) -> Result<(), Error> { write_str(self.out, v); Ok(()) }
    fn serialize_char(self, v: char) -> Result<(), Error> { write_str(self.out, v.encode_utf8(&mut [0; 4])); Ok(()) }
    key_num!(serialize_i8 i8, serialize_i16 i16, serialize_i32 i32, serialize_i64 i64, serialize_u8 u8, serialize_u16 u16, serialize_u32 u32, serialize_u64 u64);
    fn serialize_bool(self, v: bool) -> Result<(), Error> { write_str(self.out, if v { "true" } else { "false" }); Ok(()) }
    fn serialize_unit_variant(self, _: &'static str, _: u32, variant: &'static str) -> Result<(), Error> { write_str(self.out, variant); Ok(()) }
    fn serialize_newtype_struct<T: ?Sized + Serialize>(self, _: &'static str, v: &T) -> Result<(), Error> { v.serialize(self) }
    fn serialize_f32(self, _: f32) -> Result<(), Error> { Err(Error("float key".into())) }
    fn serialize_f64(self, _: f64) -> Result<(), Error> { Err(Error("float key".into())) }
    fn serialize_bytes(self, _: &[u8]) -> Result<(), Error> { Err(Error("bytes key".into())) }
    fn serialize_none(self) -> Result<(), Error> { Err(Error("none key".into())) }
    fn serialize_some<T: ?Sized + Serialize>(self, _: &T) -> Result<(), Error> { Err(Error("some key".into())) }
    fn serialize_unit(self) -> Result<(), Error> { Err(Error("unit key".into())) }
    fn serialize_unit_struct(self, _: &'static str) -> Result<(), Error> { Err(Error("unit key".into())) }
    fn serialize_newtype_variant<T: ?Sized + Serialize>(self, _: &'static str, _: u32, _: &'static str, _: &T) -> Result<(), Error> { Err(Error("variant key".into())) }
    fn serialize_seq(self, _: Option<usize>) -> Result<Self::SerializeSeq, Error> { Err(Error("seq key".into())) }
    fn serialize_tuple(self, _: usize) -> Result<Self::SerializeTuple, Error> { Err(Error("tuple key".into())) }
    fn serialize_tuple_struct(self, _: &'static str, _: usize) -> Result<Self::SerializeTupleStruct, Error> { Err(Error("tuple key".into())) }
    fn serialize_tuple_variant(self, _: &'static str, _: u32, _: &'static str, _: usize) -> Result<Self::SerializeTupleVariant, Error> { Err(Error("tuple key".into())) }
    fn serialize_map(self, _: Option<usize>) -> Result<Self::SerializeMap, Error> { Err(Error("map key".into())) }
    fn serialize_struct(self, _: &'static str, _: usize) -> Result<Self::SerializeStruct, Error> { Err(Error("struct key".into())) }
    fn serialize_struct_variant(self, _: &'static str, _: u32, _: &'static str, _: usize) -> Result<Self::SerializeStructVariant, Error> { Err(Error("struct key".into())) }
}

impl<'a, 'b> ser::SerializeMap for Compound<'a, 'b> {
    type Ok = (); type Error = Error;
    fn serialize_key<T: ?Sized + Serialize>(&mut self, k: &T) -> Result<(), Error> { self.sep(); k.serialize(KeySer { out: self.ser.out }) }
    fn serialize_value<T: ?Sized + Serialize>(&mut self, v: &T) -> Result<(), Error> { self.ser.out.push(b':'); v.serialize(&mut *self.ser) }
    fn end(self) -> Result<(), Error> { self.ser.out.push(b'}'); Ok(()) }
}
impl<'a, 'b> ser::SerializeStruct for Compound<'a, 'b> {
    type Ok = (); type Error = Error;
    fn serialize_field<T: ?Sized + Serialize>(&mut self, key: &'static str, v: &T) -> Result<(), Error> {
        self.sep(); write_str(self.ser.out, key); self.ser.out.push(b':'); v.serialize(&mut *self.ser)
    }
    fn end(self) -> Result<(), Error> { self.ser.out.push(b'}'); Ok(()) }
}
impl<'a, 'b> ser::SerializeStructVariant for Compound<'a, 'b> {
    type Ok = (); type Error = Error;
    fn serialize_field<T: ?Sized + Serialize>(&mut self, key: &'static str, v: &T) -> Result<(), Error> {
        self.sep(); write_str(self.ser.out, key); self.ser.out.push(b':'); v.serialize(&mut *self.ser)
    }
    fn end(self) -> Result<(), Error> { self.ser.out.extend_from_slice(b"}}"); Ok(()) }
}

/// Binary exchange with the bridge: sequences travel not inside the JSON string but as a separate block of bytes after
/// the JSON. In the JSON their place is taken by {"$b":[offset,length]}. Switched on by the bridge for the duration of
/// a call (`blob::with`).
pub mod blob {
    use std::cell::{Cell, RefCell};
    thread_local! {
        static IN: Cell<(*const u8, usize)> = const { Cell::new((std::ptr::null(), 0)) };
        static OUT: RefCell<Option<Vec<u8>>> = const { RefCell::new(None) };
    }
    /// A call to `f` with the input block `input`; returns the result of `f` and the output block.
    pub fn with<R>(input: &[u8], f: impl FnOnce() -> R) -> (R, Vec<u8>) {
        IN.with(|c| c.set((input.as_ptr(), input.len())));
        OUT.with(|o| *o.borrow_mut() = Some(Vec::new()));
        struct Reset;
        impl Drop for Reset {
            fn drop(&mut self) { IN.with(|c| c.set((std::ptr::null(), 0))); OUT.with(|o| *o.borrow_mut() = None); }
        }
        let guard = Reset;
        let r = f();
        let out = OUT.with(|o| o.borrow_mut().take().unwrap_or_default());
        drop(guard);
        (r, out)
    }
    /// Whether binary exchange is on (a call is going through the bridge with a block).
    pub fn active() -> bool { OUT.with(|o| o.borrow().is_some()) }
    /// A piece of the input block.
    pub fn input(off: usize, len: usize) -> Option<Vec<u8>> {
        IN.with(|c| {
            let (p, n) = c.get();
            if p.is_null() || off.checked_add(len)? > n { return None; }
            Some(unsafe { std::slice::from_raw_parts(p.add(off), len) }.to_vec())
        })
    }
    /// Put bytes into the output block; None — binary exchange is off (a string is written instead).
    pub fn output(b: &[u8]) -> Option<(usize, usize)> {
        OUT.with(|o| {
            let mut o = o.borrow_mut();
            let v = o.as_mut()?;
            let off = v.len();
            v.extend_from_slice(b);
            Some((off, b.len()))
        })
    }
}

/// A sequence string ⇄ Vec<u8>: in JSON the bases are a string (or a reference to the binary block), not an array of numbers.
pub mod ascii {
    use serde::{de, ser::SerializeMap, Deserializer, Serializer};
    pub fn serialize<S: Serializer>(v: &[u8], s: S) -> Result<S::Ok, S::Error> {
        if crate::bin::active() { return s.serialize_bytes(v); }
        if v.len() >= 64 {
            if let Some((off, len)) = super::blob::output(v) {
                let mut m = s.serialize_map(Some(1))?;
                m.serialize_entry("$b", &[off, len])?;
                return m.end();
            }
        }
        match std::str::from_utf8(v) {
            Ok(t) => s.serialize_str(t),
            Err(_) => s.serialize_str(&String::from_utf8_lossy(v)),
        }
    }
    struct V;
    impl<'de> de::Visitor<'de> for V {
        type Value = Vec<u8>;
        fn expecting(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result { f.write_str("sequence string or {\"$b\":[off,len]}") }
        fn visit_str<E: de::Error>(self, v: &str) -> Result<Vec<u8>, E> { Ok(v.as_bytes().to_vec()) }
        fn visit_string<E: de::Error>(self, v: String) -> Result<Vec<u8>, E> { Ok(v.into_bytes()) }
        fn visit_map<A: de::MapAccess<'de>>(self, mut m: A) -> Result<Vec<u8>, A::Error> {
            let mut out = None;
            while let Some(k) = m.next_key::<String>()? {
                if k == "$b" {
                    let [off, len]: [usize; 2] = m.next_value()?;
                    out = Some(super::blob::input(off, len).ok_or_else(|| de::Error::custom("bad blob reference"))?);
                } else { m.next_value::<de::IgnoredAny>()?; }
            }
            out.ok_or_else(|| de::Error::custom("no $b"))
        }
    }
    pub fn deserialize<'de, D: Deserializer<'de>>(d: D) -> Result<Vec<u8>, D::Error> { d.deserialize_any(V) }
}

/// The same for lists of sequences.
pub mod ascii_vec {
    use serde::{Deserialize, Deserializer, Serialize, Serializer};
    #[derive(Serialize, Deserialize)]
    struct W(#[serde(with = "super::ascii")] Vec<u8>);
    pub fn serialize<S: Serializer>(v: &[Vec<u8>], s: S) -> Result<S::Ok, S::Error> {
        s.collect_seq(v.iter().map(|x| W(x.clone())))
    }
    pub fn deserialize<'de, D: Deserializer<'de>>(d: D) -> Result<Vec<Vec<u8>>, D::Error> {
        Ok(Vec::<W>::deserialize(d)?.into_iter().map(|w| w.0).collect())
    }
}

/// An f64 on input: a number or "nan" / "inf" / "-inf".
pub mod f64s {
    use serde::{de, Deserializer};
    struct V;
    impl<'de> de::Visitor<'de> for V {
        type Value = f64;
        fn expecting(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result { f.write_str("number") }
        fn visit_f64<E>(self, v: f64) -> Result<f64, E> { Ok(v) }
        fn visit_i64<E>(self, v: i64) -> Result<f64, E> { Ok(v as f64) }
        fn visit_u64<E>(self, v: u64) -> Result<f64, E> { Ok(v as f64) }
        fn visit_str<E: de::Error>(self, v: &str) -> Result<f64, E> {
            match v { "nan" => Ok(f64::NAN), "inf" => Ok(f64::INFINITY), "-inf" => Ok(f64::NEG_INFINITY), _ => Err(E::custom("bad number")) }
        }
    }
    pub fn deserialize<'de, D: Deserializer<'de>>(d: D) -> Result<f64, D::Error> { d.deserialize_any(V) }
}

/// A table of numbers (model parameters): in JSON either an array of numbers (non-numeric ones as strings) or a
/// reference to the binary block {"$b":[offset,length]} holding little-endian f64 values; this is how large tables
/// cross the bridge without any JSON parsing.
pub mod f64_table {
    use serde::{de, Deserializer, Serialize, Serializer};
    pub fn serialize<S: Serializer>(v: &[f64], s: S) -> Result<S::Ok, S::Error> { v.serialize(s) }
    struct V;
    impl<'de> de::Visitor<'de> for V {
        type Value = Vec<f64>;
        fn expecting(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result { f.write_str("numbers or {\"$b\":[off,len]}") }
        fn visit_seq<A: de::SeqAccess<'de>>(self, mut a: A) -> Result<Vec<f64>, A::Error> {
            #[derive(serde::Deserialize)]
            struct F(#[serde(deserialize_with = "super::f64s::deserialize")] f64);
            let mut out = Vec::with_capacity(a.size_hint().unwrap_or(0));
            while let Some(F(x)) = a.next_element::<F>()? { out.push(x); }
            Ok(out)
        }
        fn visit_map<A: de::MapAccess<'de>>(self, mut m: A) -> Result<Vec<f64>, A::Error> {
            let mut out = None;
            while let Some(k) = m.next_key::<String>()? {
                if k == "$b" {
                    let [off, len]: [usize; 2] = m.next_value()?;
                    let b = super::blob::input(off, len).ok_or_else(|| de::Error::custom("bad blob reference"))?;
                    out = Some(b.chunks_exact(8).map(|c| f64::from_le_bytes(c.try_into().unwrap())).collect());
                } else { m.next_value::<de::IgnoredAny>()?; }
            }
            out.ok_or_else(|| de::Error::custom("no $b"))
        }
    }
    pub fn deserialize<'de, D: Deserializer<'de>>(d: D) -> Result<Vec<f64>, D::Error> { d.deserialize_any(V) }
}

pub mod f64_table_opt {
    use serde::{Deserialize, Deserializer, Serialize, Serializer};
    pub fn serialize<S: Serializer>(v: &Option<Vec<f64>>, s: S) -> Result<S::Ok, S::Error> { v.serialize(s) }
    #[derive(Deserialize)]
    struct W(#[serde(with = "super::f64_table")] Vec<f64>);
    pub fn deserialize<'de, D: Deserializer<'de>>(d: D) -> Result<Option<Vec<f64>>, D::Error> { Ok(Option::<W>::deserialize(d)?.map(|w| w.0)) }
}

#[cfg(test)]
mod tests {
    #[test]
    fn writes_like_serde_json() {
        let strings = ["", "plain ASCII text longer than eight", "кириллица и ±°", "quote\" and \\ slash", "tab\tnl\ncr\r",
            "\u{1}\u{1f}\u{7f}", "ровно8\"", "12345678\"9", "\u{0}abcdefgh"];
        for t in strings {
            assert_eq!(super::to_string(t).unwrap(), serde_json::to_string(t).unwrap(), "{t:?}");
        }
        for v in [0i64, 7, -7, 10, 99, 100, -100, i64::MAX, i64::MIN, 1234567890123] {
            assert_eq!(super::to_string(&v).unwrap(), v.to_string());
        }
        assert_eq!(super::to_string(&u64::MAX).unwrap(), u64::MAX.to_string());
        for v in [0.0f64, -0.0, 1.0, -2.0, 0.1, 1.5e-7, 123456.789, 1e15, 1e300, f64::MIN_POSITIVE] {
            let ours = super::to_string(&v).unwrap();
            let back: f64 = ours.parse().unwrap();
            assert!(back == v, "{v} -> {ours}");
        }
        assert_eq!(super::to_string(&-0.0f64).unwrap(), "0");
        assert_eq!(super::to_string(&f64::NAN).unwrap(), "\"nan\"");
    }
}

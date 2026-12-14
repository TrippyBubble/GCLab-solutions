//! Reading the bridge's arguments: plain serde_json, except that wherever a floating-point number is expected the
//! strings "nan", "inf", "-inf" are accepted as well — that is how non-numeric floating-point values arrive across the
//! bridge. A wrapper around any Deserializer: every call is forwarded inside, and nested values get the wrapper put on anew.

use serde::de::{self, DeserializeSeed, Deserializer, Visitor};
use std::fmt;

pub fn from_slice<T: de::DeserializeOwned>(b: &[u8]) -> Result<T, serde_json::Error> {
    let mut d = serde_json::Deserializer::from_slice(b);
    let v = T::deserialize(Wrap(&mut d))?;
    d.end()?;
    Ok(v)
}

pub struct Wrap<D>(pub D);

struct Seed<S>(S);
impl<'de, S: DeserializeSeed<'de>> DeserializeSeed<'de> for Seed<S> {
    type Value = S::Value;
    fn deserialize<D: Deserializer<'de>>(self, d: D) -> Result<S::Value, D::Error> { self.0.deserialize(Wrap(d)) }
}

struct Vis<V>(V);

macro_rules! fwd_visit {
    ($($f:ident $t:ty),*) => { $(fn $f<E: de::Error>(self, v: $t) -> Result<V::Value, E> { self.0.$f(v) })* };
}

impl<'de, V: Visitor<'de>> Visitor<'de> for Vis<V> {
    type Value = V::Value;
    fn expecting(&self, f: &mut fmt::Formatter) -> fmt::Result { self.0.expecting(f) }
    fwd_visit!(visit_bool bool, visit_i8 i8, visit_i16 i16, visit_i32 i32, visit_i64 i64, visit_u8 u8, visit_u16 u16, visit_u32 u32,
        visit_u64 u64, visit_f32 f32, visit_f64 f64, visit_char char, visit_str &str, visit_borrowed_str &'de str, visit_string String,
        visit_bytes &[u8], visit_borrowed_bytes &'de [u8], visit_byte_buf Vec<u8>, visit_i128 i128, visit_u128 u128);
    fn visit_none<E: de::Error>(self) -> Result<V::Value, E> { self.0.visit_none() }
    fn visit_unit<E: de::Error>(self) -> Result<V::Value, E> { self.0.visit_unit() }
    fn visit_some<D: Deserializer<'de>>(self, d: D) -> Result<V::Value, D::Error> { self.0.visit_some(Wrap(d)) }
    fn visit_newtype_struct<D: Deserializer<'de>>(self, d: D) -> Result<V::Value, D::Error> { self.0.visit_newtype_struct(Wrap(d)) }
    fn visit_seq<A: de::SeqAccess<'de>>(self, a: A) -> Result<V::Value, A::Error> { self.0.visit_seq(Seq(a)) }
    fn visit_map<A: de::MapAccess<'de>>(self, a: A) -> Result<V::Value, A::Error> { self.0.visit_map(Map(a)) }
    fn visit_enum<A: de::EnumAccess<'de>>(self, a: A) -> Result<V::Value, A::Error> { self.0.visit_enum(Enum(a)) }
}

struct Seq<A>(A);
impl<'de, A: de::SeqAccess<'de>> de::SeqAccess<'de> for Seq<A> {
    type Error = A::Error;
    fn next_element_seed<T: DeserializeSeed<'de>>(&mut self, s: T) -> Result<Option<T::Value>, A::Error> { self.0.next_element_seed(Seed(s)) }
    fn size_hint(&self) -> Option<usize> { self.0.size_hint() }
}
struct Map<A>(A);
impl<'de, A: de::MapAccess<'de>> de::MapAccess<'de> for Map<A> {
    type Error = A::Error;
    fn next_key_seed<K: DeserializeSeed<'de>>(&mut self, s: K) -> Result<Option<K::Value>, A::Error> { self.0.next_key_seed(Seed(s)) }
    fn next_value_seed<T: DeserializeSeed<'de>>(&mut self, s: T) -> Result<T::Value, A::Error> { self.0.next_value_seed(Seed(s)) }
    fn size_hint(&self) -> Option<usize> { self.0.size_hint() }
}
struct Enum<A>(A);
impl<'de, A: de::EnumAccess<'de>> de::EnumAccess<'de> for Enum<A> {
    type Error = A::Error;
    type Variant = Variant<A::Variant>;
    fn variant_seed<T: DeserializeSeed<'de>>(self, s: T) -> Result<(T::Value, Self::Variant), A::Error> {
        let (v, a) = self.0.variant_seed(Seed(s))?;
        Ok((v, Variant(a)))
    }
}
struct Variant<A>(A);
impl<'de, A: de::VariantAccess<'de>> de::VariantAccess<'de> for Variant<A> {
    type Error = A::Error;
    fn unit_variant(self) -> Result<(), A::Error> { self.0.unit_variant() }
    fn newtype_variant_seed<T: DeserializeSeed<'de>>(self, s: T) -> Result<T::Value, A::Error> { self.0.newtype_variant_seed(Seed(s)) }
    fn tuple_variant<V: Visitor<'de>>(self, len: usize, v: V) -> Result<V::Value, A::Error> { self.0.tuple_variant(len, Vis(v)) }
    fn struct_variant<V: Visitor<'de>>(self, f: &'static [&'static str], v: V) -> Result<V::Value, A::Error> { self.0.struct_variant(f, Vis(v)) }
}

/// A number: from a number or from the string "nan" / "inf" / "-inf".
struct Float<V>(V);
impl<'de, V: Visitor<'de>> Visitor<'de> for Float<V> {
    type Value = V::Value;
    fn expecting(&self, f: &mut fmt::Formatter) -> fmt::Result { self.0.expecting(f) }
    fn visit_f64<E: de::Error>(self, v: f64) -> Result<V::Value, E> { self.0.visit_f64(v) }
    fn visit_i64<E: de::Error>(self, v: i64) -> Result<V::Value, E> { self.0.visit_f64(v as f64) }
    fn visit_u64<E: de::Error>(self, v: u64) -> Result<V::Value, E> { self.0.visit_f64(v as f64) }
    fn visit_str<E: de::Error>(self, v: &str) -> Result<V::Value, E> {
        match v {
            "nan" => self.0.visit_f64(f64::NAN),
            "inf" => self.0.visit_f64(f64::INFINITY),
            "-inf" => self.0.visit_f64(f64::NEG_INFINITY),
            _ => Err(E::invalid_type(de::Unexpected::Str(v), &"number")),
        }
    }
}

macro_rules! fwd_de {
    ($($f:ident),*) => { $(fn $f<V: Visitor<'de>>(self, v: V) -> Result<V::Value, D::Error> { self.0.$f(Vis(v)) })* };
}

impl<'de, D: Deserializer<'de>> Deserializer<'de> for Wrap<D> {
    type Error = D::Error;
    fwd_de!(deserialize_any, deserialize_bool, deserialize_i8, deserialize_i16, deserialize_i32, deserialize_i64, deserialize_u8,
        deserialize_u16, deserialize_u32, deserialize_u64, deserialize_char, deserialize_str, deserialize_string, deserialize_bytes,
        deserialize_byte_buf, deserialize_option, deserialize_unit, deserialize_seq, deserialize_map, deserialize_identifier,
        deserialize_ignored_any, deserialize_i128, deserialize_u128);
    fn deserialize_f32<V: Visitor<'de>>(self, v: V) -> Result<V::Value, D::Error> { self.0.deserialize_any(Float(v)) }
    fn deserialize_f64<V: Visitor<'de>>(self, v: V) -> Result<V::Value, D::Error> { self.0.deserialize_any(Float(v)) }
    fn deserialize_unit_struct<V: Visitor<'de>>(self, n: &'static str, v: V) -> Result<V::Value, D::Error> { self.0.deserialize_unit_struct(n, Vis(v)) }
    fn deserialize_newtype_struct<V: Visitor<'de>>(self, n: &'static str, v: V) -> Result<V::Value, D::Error> { self.0.deserialize_newtype_struct(n, Vis(v)) }
    fn deserialize_tuple<V: Visitor<'de>>(self, len: usize, v: V) -> Result<V::Value, D::Error> { self.0.deserialize_tuple(len, Vis(v)) }
    fn deserialize_tuple_struct<V: Visitor<'de>>(self, n: &'static str, len: usize, v: V) -> Result<V::Value, D::Error> { self.0.deserialize_tuple_struct(n, len, Vis(v)) }
    fn deserialize_struct<V: Visitor<'de>>(self, n: &'static str, f: &'static [&'static str], v: V) -> Result<V::Value, D::Error> { self.0.deserialize_struct(n, f, Vis(v)) }
    fn deserialize_enum<V: Visitor<'de>>(self, n: &'static str, vs: &'static [&'static str], v: V) -> Result<V::Value, D::Error> { self.0.deserialize_enum(n, vs, Vis(v)) }
    fn is_human_readable(&self) -> bool { self.0.is_human_readable() }
}

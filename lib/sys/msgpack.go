package sys

import (
	"cmp"
	"encoding"
	"reflect"
	"slices"
	"strings"
	"sync"

	"github.com/vmihailenco/msgpack/v5"
)

// sortedMapRoots holds the types SortMapKeys has walked.
var sortedMapRoots sync.Map

// types whose values encode themselves; a map type that is one of them keeps its own encoding
var selfEncoders = []reflect.Type{
	reflect.TypeFor[msgpack.CustomEncoder](),
	reflect.TypeFor[msgpack.Marshaler](),
	reflect.TypeFor[encoding.BinaryMarshaler](),
	reflect.TypeFor[encoding.TextMarshaler](),
}

// SortMapKeys makes msgpack write every map a value of v's type can hold, at any depth, with
// its keys in ascending order. msgpack writes a map in Go's map order, which changes from run
// to run, so the same data would give a different file each time. SetSortMapKeys does not
// help, as it covers only map[string]string and map[string]interface{}. Maps held in
// interface values are not reached.
//
// msgpack keeps the encoders of a struct's fields from the first time it encodes or decodes
// the struct, so SortMapKeys must run before the first msgpack call that reaches v's type.
// Serialize and Restore call it; code that calls msgpack itself calls SortMapKeys first.
func SortMapKeys(v any) {
	t := reflect.TypeOf(v)
	if t == nil {
		return
	}
	if _, ok := sortedMapRoots.Load(t); ok {
		return
	}
	registerSortedMaps(t, make(map[reflect.Type]bool))
	sortedMapRoots.Store(t, struct{}{})
}

func registerSortedMaps(t reflect.Type, seen map[reflect.Type]bool) {
	if seen[t] {
		return
	}
	seen[t] = true

	switch t.Kind() {
	case reflect.Pointer, reflect.Slice, reflect.Array:
		registerSortedMaps(t.Elem(), seen)
	case reflect.Map:
		if !encodesItself(t) {
			msgpack.Register(reflect.Zero(t).Interface(), encodeSortedMap, nil)
		}
		registerSortedMaps(t.Key(), seen)
		registerSortedMaps(t.Elem(), seen)
	case reflect.Struct:
		for i := range t.NumField() {
			registerSortedMaps(t.Field(i).Type, seen)
		}
	}
}

func encodesItself(t reflect.Type) bool {
	for _, i := range selfEncoders {
		if t.Implements(i) || reflect.PointerTo(t).Implements(i) {
			return true
		}
	}
	return false
}

// encodeSortedMap writes a map as msgpack does, with its keys in ascending order.
func encodeSortedMap(e *msgpack.Encoder, v reflect.Value) error {
	if v.IsNil() {
		return e.EncodeNil()
	}
	if err := e.EncodeMapLen(v.Len()); err != nil {
		return err
	}

	// most maps in the bins hold one entry; with nothing to sort, write it as msgpack does
	if v.Len() < 2 {
		for it := v.MapRange(); it.Next(); {
			if err := encodeEntry(e, it.Key(), it.Value()); err != nil {
				return err
			}
		}
		return nil
	}

	type entry struct{ key, value reflect.Value }
	entries := make([]entry, 0, v.Len())
	for it := v.MapRange(); it.Next(); {
		entries = append(entries, entry{it.Key(), it.Value()})
	}
	slices.SortFunc(entries, func(a, b entry) int { return compareKeys(a.key, b.key) })

	for _, i := range entries {
		if err := encodeEntry(e, i.key, i.value); err != nil {
			return err
		}
	}
	return nil
}

func encodeEntry(e *msgpack.Encoder, key, value reflect.Value) error {
	if err := e.EncodeValue(key); err != nil {
		return err
	}
	return e.EncodeValue(value)
}

// compareKeys orders two map keys of the same type: numbers, strings and booleans by value,
// structs and arrays field by field or element by element, pointers and interfaces by what
// they hold, nil first.
func compareKeys(a, b reflect.Value) int {
	switch a.Kind() {
	case reflect.String:
		return strings.Compare(a.String(), b.String())
	case reflect.Int, reflect.Int8, reflect.Int16, reflect.Int32, reflect.Int64:
		return cmp.Compare(a.Int(), b.Int())
	case reflect.Uint, reflect.Uint8, reflect.Uint16, reflect.Uint32, reflect.Uint64, reflect.Uintptr:
		return cmp.Compare(a.Uint(), b.Uint())
	case reflect.Float32, reflect.Float64:
		return cmp.Compare(a.Float(), b.Float())
	case reflect.Complex64, reflect.Complex128:
		return cmp.Or(cmp.Compare(real(a.Complex()), real(b.Complex())), cmp.Compare(imag(a.Complex()), imag(b.Complex())))
	case reflect.Bool:
		return compareBool(a.Bool(), b.Bool())
	case reflect.Struct:
		for i := range a.NumField() {
			if c := compareKeys(a.Field(i), b.Field(i)); c != 0 {
				return c
			}
		}
	case reflect.Array:
		for i := range a.Len() {
			if c := compareKeys(a.Index(i), b.Index(i)); c != 0 {
				return c
			}
		}
	case reflect.Pointer, reflect.Interface:
		if a.IsNil() || b.IsNil() {
			return compareBool(!a.IsNil(), !b.IsNil())
		}
		if a.Elem().Type() != b.Elem().Type() {
			return strings.Compare(a.Elem().Type().String(), b.Elem().Type().String())
		}
		return compareKeys(a.Elem(), b.Elem())
	}
	return 0
}

func compareBool(a, b bool) int {
	switch {
	case a == b:
		return 0
	case b:
		return -1
	}
	return 1
}

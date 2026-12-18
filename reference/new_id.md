# Identifier

Generate a new unique identifier.

## Usage

``` r
new_id()
```

## Value

`"Id"` object.

## Details

Identifiers are made using the
[`uuid::UUIDgenerate()`](https://rdrr.io/pkg/uuid/man/UUIDgenerate.html).

## See also

[`uuid::UUIDgenerate()`](https://rdrr.io/pkg/uuid/man/UUIDgenerate.html).

## Examples

``` r
# create new id
i <- new_id()

# print id
print(i)
#> id: 41da9f81-641f-40c4-9bdc-c6f0a790eafa

# convert to character
as.character(i)
#> [1] "41da9f81-641f-40c4-9bdc-c6f0a790eafa"

# check if it is an Id object
is.Id(i)
#> [1] TRUE
```

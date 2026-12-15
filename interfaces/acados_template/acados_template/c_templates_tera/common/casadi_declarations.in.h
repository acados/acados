{% macro casadi(name, scalar_type="real_t") -%}
int {{ name }}(const {{ scalar_type }}** arg, {{ scalar_type }}** res, int* iw, {{ scalar_type }}* w, void *mem);
int {{ name }}_work(int *, int *, int *, int *);
const int *{{ name }}_sparsity_in(int);
const int *{{ name }}_sparsity_out(int);
int {{ name }}_n_in(void);
int {{ name }}_n_out(void);
{%- endmacro %}

{% macro external(name) -%}
int {{ name }}(void **, void **, void *);
{%- endmacro %}

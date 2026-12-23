# Высоконадёжные системы реального времени

1. [Теория](docs/theory.pdf) — формальная семантика и ассоциативность сложения `Vector3D`.
2. [Практика](docs/practice.pdf) — баллистический перелёт с высоты 200 км до поверхности Луны в плоской круговой ограниченной задаче трёх тел.

## Сборка

Нужны GNU Make, GCC с поддержкой C++23 и заголовки двух библиотек.

- [SBLite](https://github.com/LMerkin/SBLite/tree/5be9ee9702476b8bfc8ef57bb30ea64fb04348c9) — физические параметры, размерные типы и интегратор Tsit5. Доступ к репозиторию предоставляет автор.
- [DimTypes](https://github.com/LMerkin/DimTypes/tree/46c995576b5bef22a9bd229091c259b866dc400c) — проверка размерностей при компиляции.

Если каталоги `SBLite`, `DimTypes` и `real_time_systems` лежат рядом, из корня проекта достаточно выполнить

```bash
make
./build/transfer
make test
```

Для распакованных архивов можно явно указать каталоги, содержащие `Include`.

```bash
make SBLITE=../SBLite-main DIMTYPES=../DimTypes-main
```

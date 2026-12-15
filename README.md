# OTB — Open Tech Base

**Открытая техническая база человечества: технологии для процветания жизни во Вселенной.**

`otb-cam` — экспериментальный 4-осевой (поворотный) CAM-генератор: из STL-модели
получает траектории и G-код для LinuxCNC. Написан на Rust; геометрия — на
`BREP_cam` 0.28 (B-rep ядро, вендоренная копия в `vendor/BREP_cam`).

## Что умеет

| Подкоманда | Что делает |
|---|---|
| `finish` | чистовая: `RotaryFinish` со `spiral: true` — спираль с непрерывным вращением A |
| `layers` | черновая: слои `stock_to_leave` (зигзаг, чередование направления) |
| `rough` | черновая проходами |
| `wrap`, `wrap-dispatch` | обёртка траектории на цилиндр |
| `nc` | пересобрать/переписать NC |
| `profile` | профилирование |

Параметры: `--tolerance`, `--stepover`, `--sample-step`, `--range LO,HI`,
`--stock-to-leave`, `--passes`, `--flute-length`, `--to-nut`, `--threads`,
`--sweep` (независимая проверка зарезов), `--gouge-check`.

## Документация

- [`docs/segment-selection-by-z-sign.md`](docs/segment-selection-by-z-sign.md) —
  выбор участков по знаку Z: ближняя/дальняя ветвь, правило `Z = 0` (кончик на
  оси, центр шара на радиусе R) и проверки drop/chord.

## Сборка

```bash
cargo build --release
```

Нужен Rust (edition 2024). Меш детали читается из константы `STL_PATH` в
`src/main.rs` (по умолчанию — `part-small.stl` в рабочем каталоге разработчика;
поправьте под себя).

## Пример

```bash
cargo run --release -- finish --tolerance 0.15 --stepover 1.5 --range -5,310 --spiral
```

Проверка: `--sweep 0.05` (пересэмплинг траектории и шар фрезы против меша),
затем `rs274` на LinuxCNC: `rs274 -i <ini> -g файл /tmp/out.ngc`, ожидается `executing`.

## Что проверено

- черновая 15 слоёв и чистовая спираль — 0 точек глубже 0,15 мм (sweep);
- max Z ≤ 61 мм (предел станка), отводы Z60;
- синтаксис: `G21 G17 G90 G94 G40 G49 G80`, `G64 P0.100`, `F6000` в каждом кадре,
  строки ≤ 175 символов, без `%`/`O`-слов/вложенных скобок;
- 4-осевой боковой добор (`wall`) — см. `examples/dobor-wall-example.nc`.

## Ограничения

Экспериментальный код. Проверяйте траектории на станке; автор не отвечает за
последствия. Некоторые стратегии (добор боком, обход стенки) развиваются в
отдельной ветке разработки и в этой копии могут быть представлены не полностью.

## Лицензия и вклад

- Наш код — под лицензией OTB (см. `LICENSE`): MIT + условие возврата
  модификаций через PR с безотзывной передачей прав (по образцу BREP_cam).
- `vendor/BREP_cam` — © 2025 Autodrop3d LLC, собственная лицензия
  (см. `vendor/BREP_cam/LICENSE.md`); наши патчи отправлены upstream PR #2 и #3.
- Вклад: `CLA.md` — что писать в PR (передача прав на вашу правку).
- Оболочка gaxis-4ax (скин gscreen, GPL-2.0) идёт отдельным репозиторием.

Связаться / прислать PR: https://github.com/waromn/otb-cam

© 2026 Omn (waromn)

---

**English.** OTB (Open Tech Base / Humanity's Open Tech Base) is an experimental
4-axis rotary CAM generator: from an STL model to toolpaths and G-code for
LinuxCNC. Rust; geometry by BREP_cam 0.28 (vendored). License: MIT + contribute
back modifications via pull request with irrevocable copyright assignment (see
LICENSE). Experimental; test before machining.

## Поддержать / Support

- Крипта (BTC, ETH/USDT, USDT TRC-20, LTC): https://waromn.github.io/donate/
- Зеркала: https://donate-waromn.netlify.app/ · https://donate-waromn.pages.dev/
- Boosty / другие каналы — будут добавлены после регистрации.

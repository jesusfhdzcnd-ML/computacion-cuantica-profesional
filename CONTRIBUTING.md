# Guía de Contribución (`CONTRIBUTING.md`)

¡Gracias por tu interés en mejorar esta guía de computación cuántica! Este repositorio está pensado para que estudiantes de física, matemáticas e ingeniería puedan aprender desde los fundamentos hasta nivel profesional con rigor matemático y código verificable.

---

## ¿Cómo puedes contribuir?

1. **Corregir erratas o mejorar explicaciones teóricas:**
   - Si encuentras un signo, convención o explicación confusa en `docs/*.md` o en los capítulos LaTeX de `pdf/capitulos/*.tex`, abre un *Issue* o envía un *Pull Request* indicando la ecuación y el módulo afectado.
2. **Proponer soluciones alternativas a los problemas:**
   - En los capítulos de `pdf/capitulos/` valoramos especialmente mostrar **múltiples vías** para resolver un mismo problema (por ejemplo: algebraica, geométrica, imagen de Heisenberg o representación en $\mathbb{F}_2$).
3. **Añadir nuevos experimentos o soluciones a ejercicios:**
   - Los ejercicios de nivel investigador al final de cada módulo en `docs/` son un punto de partida ideal para contribuir scripts reproducibles.

---

## Estándares de Calidad del Repositorio

### Código Python (`src/` y `scripts/`)
- **Tipado y docstrings:** Usa *type hints* en todas las funciones públicas y docstrings claros que expliquen tanto *qué* hace la función como el *porqué físico/matemático*.
- **Comentarios pedagógicos:** Comenta las convenciones de orden de bits (big-endian vs. little-endian), signos de fase y equivalencias teóricas clave.
- **Aserciones físicas obligatorias:** Todo script nuevo o modificado debe incluir `assert` que validen leyes de conservación, cotas teóricas o convergencia numérica.
- **Compatibilidad multiplataforma:** Configura `matplotlib.use("Agg")` antes de importar `pyplot` y evita dependencias no portables o APIs deprecadas.

### Manual LaTeX (`pdf/`)
- Mantén la modularidad editando los archivos correspondientes en `pdf/capitulos/`.
- Usa exclusivamente macros estándar (`\ket`, `\bra`, `\Tr`, `\id`, `\Ftwo`) y evita caracteres Unicode matemáticos crudos dentro de archivos `.tex` para garantizar compilación limpia con `pdflatex`.
- Verifica que no haya referencias rotas ni `Overfull \hbox` severos al compilar.

---

## Verificación Obligatoria Antes de Enviar un Pull Request

Ejecuta la suite completa de Python y (si editaste archivos `.tex`) recompila el PDF:

```powershell
# En Windows (entorno Python 3.11)
.\.venv\Scripts\python.exe scripts/run_all.py
.\.venv\Scripts\python.exe scripts/build_pdf.py
```

```bash
# En Linux / macOS
python scripts/run_all.py
python scripts/build_pdf.py
```

Todos los scripts deben finalizar con código `0` y las gráficas actualizadas en `outputs/`.

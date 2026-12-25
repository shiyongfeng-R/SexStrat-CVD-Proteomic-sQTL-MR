import openpyxl, os, subprocess

path = "./data/exposures/41467_2025_59034_MOESM3_ESM.xlsx"
print("File size:", os.path.getsize(path))
wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
print("Sheets:", wb.sheetnames)
for name in wb.sheetnames:
    ws = wb[name]
    print(f"\n=== SHEET: {name} (max_row={ws.max_row}, max_col={ws.max_column}) ===")
    for i, row in enumerate(ws.iter_rows(values_only=True)):
        if i < 5:
            print(f"Row {i}:", [str(x)[:50] if x is not None else None for x in row[:18]])
        else:
            break

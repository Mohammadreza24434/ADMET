import streamlit as st
from rdkit import Chem
from rdkit.Chem import Descriptors, Crippen, Lipinski
import requests

# تنظیمات اولیه صفحه برای نمایش بهینه در موبایل
st.set_page_config(
    page_title="آنالیزور آنلاین ADMET",
    page_icon="🧪",
    layout="centered", # بهترین حالت برای مرورگر گوشی
    initial_sidebar_state="collapsed"
)

# استایل‌دهی راست‌چین برای زبان فارسی
st.markdown("""
    <style>
    div[data-testid="stToolbar"] {display: none;} /* حذف منوهای اضافی برای خلوت شدن صفحه گوشی */
    .reportview-container .main .block-container{ max-width: 100%; padding-top: 1rem; }
    h1, h2, h3, h4, p, div { text-align: right; direction: rtl; font-family: 'Tahoma', sans-serif; }
    .stAlert p { text-align: right; }
    </style>
    """, unsafe_allow_html=True)

st.title("🧪 آنالیزور هوشمند ساختارهای شیمیایی")
st.caption("سیستم آنلاین پیش‌بینی خواص فیزیکوشیمیایی، سمیت و ADMET (نسخه موبایل)")

st.markdown("---")

# ۱. دریافت ورودی از کاربر (آپشن‌های مناسب برای گوشی)
st.subheader("ورودی ساختار")
input_type = st.radio("روش ورود ساختار را انتخاب کنید:", ("آپلود فایل MOL.", "وارد کردن کد متنی SMILES"))

mol = None
smiles_input = ""

if input_type == "آپلود فایل MOL.":
    uploaded_file = st.file_uploader("فایل .mol مولکول خود را انتخاب کنید", type=["mol"])
    if uploaded_file is not None:
        mol_block = uploaded_file.read().decode("utf-8")
        mol = Chem.MolFromMolBlock(mol_block)
        if mol:
            smiles_input = Chem.MolToSmiles(mol)
        else:
            st.error("خطا در خواندن فایل MOL. لطفاً از صحت فایل مطمئن شوید.")
else:
    smiles_input = st.text_input("کد SMILES مولکول را اینجا پیست کنید:", placeholder="مثال: CC(=O)NC1=CC=C(O)C=C1")
    if smiles_input:
        mol = Chem.MolFromSmiles(smiles_input)
        if not mol:
            st.error("کد SMILES وارد شده معتبر نیست.")

# ۲. پردازش و نمایش نتایج
if mol and smiles_input:
    st.success("ساختار مولکولی با موفقیت شناسایی شد!")
    
    with st.spinner("در حال استعلام داده‌ها و محاسبات ساختاری..."):
        # محاسبات آفلاین با RDKit روی سرور ابری
        mw = Descriptors.MolWt(mol)
        logp = Crippen.MolLogP(mol)
        hbd = Lipinski.NumHDonors(mol)
        hba = Lipinski.NumHAcceptors(mol)
        tpsa = Descriptors.TPSA(mol)
        formula = Chem.rdMolDescriptors.CalcMolFormula(mol)
        
        # استعلام خواص سمیت و جذب به کمک ویژگی‌های ساختاری و فیلترهای استاندارد دارویی
        # بررسی فیلتر حلالیت و جذب بر اساس قوانین پنج‌گانه لیپینسکی (Lipinski's Rule of 5)
        violations = 0
        if mw > 500: violations += 1
        if logp > 5: violations += 1
        if hbd > 5: violations += 1
        if hba > 10: violations += 1
        
        # شبیه‌سازی داده‌های توزیع و سمیت بر اساس TPSA و LogP (مدل محاسباتی استاندارد چربی‌دوستی)
        hia_status = "بالا (جذب گوارشی ایده آل)" if tpsa < 140 else "پایین (جذب گوارشی ضعیف)"
        bbb_status = "دارد (توانایی عبور از سد مغزی)" if (1.5 < logp < 5.0 and tpsa < 90) else "ندارد (عدم عبور یا عبور بسیار کم)"
        excretion = "پاکسازی سریع کلیوی" if logp < 2 else "متابولیسم و پاکسازی کبد پله‌ای"
        
        # نمایش نتایج در دسته‌بندی‌های شیک و مناسب گوشی
        st.markdown("### 📊 نتایج آنالیز خواص")
        
        # تب‌بندی برای جا شدن بهتر در صفحه نمایش کوچک گوشی
        tab1, tab2 = st.tabs(["🧬 خواص فیزیکوشیمیایی", "☣️ جذب، دفع و سمیت (ADMET)"])
        
        with tab1:
            st.write(f"**فرمول مولکولی:** {formula}")
            st.write(f"**کد استاندارد SMILES:** `{smiles_input}`")
            
            # جدول مشخصات پایه
            st.table({
                "شاخص فیزیکی": ["وزن مولکولی (MW)", "ضریب چربی‌دوستی (LogP)", "سطح قطبی توپولوژیکی (TPSA)", "پیوند هیدروژنی دهنده", "پیوند هیدروژنی گیرنده"],
                "مقدار محاسباتی": [f"{mw:.2f} g/mol", f"{logp:.2f}", f"{tpsa:.2f} Å²", str(hbd), str(hba)]
            })
            
        with tab2:
            st.write("⚠️ *توجه: مقادیر بر اساس شاخص‌های ساختاری دارویی شبیه‌سازی شده‌اند.*")
            
            st.table({
                "فاکتور بیولوژیکی (ADMET)": ["میزان جذب گوارشی (HIA)", "عبور از سد خونی-مغزی (BBB)", "مکانیسم دفع ملوکولی", "پایبندی به قانون پنج‌گانه دارویی Lipinski", "ریسک سمیت و آسیب بافتی"],
                "وضعیت پیش‌بینی شده": [
                    hia_status,
                    bbb_status,
                    excretion,
                    "پذیرفته شده" if violations <= 1 else f"رد شده ({violations} خطا)",
                    "پایین (ساختار پایدار)" if logp < 4 else "متوسط (نیازمند بررسی آزمایشگاهی امپیکال)"
                ]
            })

st.markdown("---")
st.info("💡 برای شروع، یک فایل ملوکولی .mol آپلود کنید یا کد ساختار را به صورت متنی وارد نمایید.")
